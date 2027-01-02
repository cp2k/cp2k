!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Exact two-component (X2C) one-electron Hamiltonian, also with k-points.
!>
!>        The modified Dirac equation of the one-electron Hamiltonian is solved in the uncontracted
!>        primitive Gaussians χ_p of the orbital basis (K. G. Dyall, J. Chem. Phys. 106, 9618
!>        (1997); W. Kutzelnigg and W. Liu, J. Chem. Phys. 123, 241102 (2005)):
!>
!>          [ V        T             ] [C_L]   [ S   0        ] [C_L]
!>          [ T   W/(4c^2) - T       ] [C_S] = [ 0   T/(2c^2) ] [C_S] ε,
!>
!>        S_pq, T_pq, V_pq: overlap, kinetic energy and nuclear attraction of χ_p and χ_q,
!>        W_pq = <∇χ_p|V|∇χ_q> (scalar part of (σ·p)V(σ·p)). The positive-energy solutions
!>        give the X2C Hamiltonian h^X2C_pq. The difference
!>
!>          Δh_μν = Σ_pq C_pμ [h^X2C - T - V]_pq C_qν,
!>
!>        with ϕ_μ(r) = Σ_p C_pμ χ_p(r) the atomic orbitals, is added to the kinetic energy matrix.
!>        With k-points, all matrices carry a k-point k (Bloch sums over cells R) and Δh_μν(k) is
!>        transformed back to the cells R of the orbital basis.
!>
!>        Spin-orbit coupling (DFT%SOC with RELATIVISTIC%METHOD X2C): with B = C_S A^† of the
!>        decoupling (C_S: small components of the positive-energy solutions,
!>        A = S C_L (C_L^† S C_L)^(-1/2)), the
!>        one-electron spin-orbit operator of the spin-free decoupling is i σ·B^† W^α B/(4c^2),
!>        W^α_pq = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q>; contracted to the atomic orbitals and scaled by
!>        the screened-nuclear-spin-orbit factors of J. C. Boettger, Phys. Rev. B 62, 7809 (2000)
!>        for the two-electron spin-orbit terms. With DFT%SOC%METHOD X2C these spin-orbit matrices
!>        are computed in the decoupling of Δh and stored in rel_control.
!>
!>        Nuclear attraction in the decoupling: every nucleus is screened, -Z erfc(α r)/r. A
!>        constant shift of V does not change Δh (up to combinations of Gaussians that are partly
!>        left out or without full small component, see x2c_correction_at_k), and the smooth part
!>        Z erf(α r)/r is nearly constant where the relativistic correction is large (close to the
!>        nuclei).
!>
!>        Parallelisation: the matrices of the primitive Gaussians in real space are DBCSR matrices
!>        with one block per atom and exponent range of the χ_p; pairs of blocks without overlap are
!>        not stored (steep functions of different atoms). The decoupling uses full matrices: at the
!>        Γ point distributed over all MPI ranks; with k-points over the MPI ranks of one k-point
!>        group, which decouples its k-points one after the other. With the k-points of the SCF,
!>        these are the groups of the SCF; for a k-point mesh of X2C itself, they are as small as
!>        the free memory allows.
!> \par History
!>      12.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE x2c_relativistic_hamiltonian
   USE ai_contraction,                  ONLY: ab_contract,&
                                              decontraction
   USE ai_kinetic,                      ONLY: kinetic
   USE ai_overlap,                      ONLY: overlap_ab
   USE ai_screened_nuclei,              ONLY: screened_nuclei_gradient,&
                                              screened_nuclei_integrals
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: allocate_gto_basis_set,&
                                              create_primitive_basis_set,&
                                              deallocate_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_gemm,&
                                              cp_cfm_hermitian_part,&
                                              cp_cfm_scale_and_add,&
                                              cp_cfm_transpose
   USE cp_cfm_diag,                     ONLY: cp_cfm_heevd,&
                                              cp_cfm_power
   USE cp_cfm_types,                    ONLY: &
        cp_cfm_copy_general, cp_cfm_create, cp_cfm_get_info, cp_cfm_release, cp_cfm_set_submatrix, &
        cp_cfm_to_cfm, cp_cfm_to_cfm_submat_general, cp_cfm_to_fm, cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_clear, dbcsr_copy, dbcsr_create, dbcsr_desymmetrize, &
        dbcsr_distribution_get, dbcsr_distribution_new, dbcsr_distribution_release, &
        dbcsr_distribution_type, dbcsr_finalize, dbcsr_get_block_p, dbcsr_get_info, &
        dbcsr_get_stored_coordinates, dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, &
        dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_p_type, &
        dbcsr_release, dbcsr_reserve_blocks, dbcsr_set, dbcsr_type, dbcsr_type_antisymmetric, &
        dbcsr_type_no_symmetry, dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_cfm,&
                                              copy_fm_to_dbcsr,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE external_potential_types,        ONLY: all_potential_type,&
                                              get_potential
   USE gamma,                           ONLY: init_md_ftable
   USE input_constants,                 ONLY: rskp_backend_fft,&
                                              soc_method_x2c
   USE input_section_types,             ONLY: section_vals_val_get
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_methods,                  ONLY: bvk_wigner_seitz_weights,&
                                              bvk_wigner_seitz_weights_scale_images,&
                                              calibrate_symmetry_phases,&
                                              kpoint_density_transform,&
                                              kpoint_env_initialize,&
                                              kpoint_init_cell_index,&
                                              kpoint_initialize
   USE kpoint_transform,                ONLY: rskp_prepared_transform_type,&
                                              rskp_transform_evaluate,&
                                              rskp_transform_next_kpoints,&
                                              rskp_transform_prepare,&
                                              rskp_transform_release
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_grid_shape,&
                                              kpoint_release,&
                                              kpoint_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: pi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: diamat_all
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB,&
                                              mp_para_env_type
   USE orbital_pointers,                ONLY: init_orbital_pointers,&
                                              ncoset,&
                                              nso
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: c_light_au
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              get_qs_kind_set,&
                                              qs_kind_type
   USE qs_neighbor_list_types,          ONLY: &
        add_neighbor_list, add_neighbor_node, allocate_neighbor_list_set, get_iterator_info, &
        get_neighbor_list_set_p, neighbor_list_iterate, neighbor_list_iterator_create, &
        neighbor_list_iterator_p_type, neighbor_list_iterator_release, neighbor_list_p_type, &
        neighbor_list_set_p_type, nl_set_sub_iterator, nl_sub_iterate, release_neighbor_list_sets
   USE qs_neighbor_lists,               ONLY: atom2d_cleanup,&
                                              build_neighbor_lists,&
                                              local_atoms_type,&
                                              pair_radius_setup
   USE rel_control_types,               ONLY: rel_control_type
   USE ri_rs_memory_budget,             ONLY: bytes_per_GB,&
                                              complex_bytes
   USE util,                            ONLY: sort
   USE virial_methods,                  ONLY: virial_pair_force
   USE virial_types,                    ONLY: virial_type

!$ USE OMP_LIB, ONLY: omp_get_max_threads, &
!$                    omp_get_thread_num
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'x2c_relativistic_hamiltonian'

   ! exponent α^2 of the screened nucleus -Z erfc(α r)/r in the decoupling, α = 0.3 bohr^-1;
   ! with the Darwin term of the smooth part, ZnO changes by less than 0.4 meV against
   ! α = 0.1 bohr^-1
   REAL(KIND=dp), PARAMETER, PRIVATE    :: screening_exponent = 0.09_dp

   ! largest number of real numbers of the primitive matrices sent in one MPI_Alltoallv (128 MiB);
   ! all blocks of a cell with few atoms go to a few ranks, whose counts must stay default integers
   INTEGER(KIND=int_8), PARAMETER, PRIVATE :: numbers_per_round = 2_int_8**24

   ! combinations of the primitive Gaussians of one l on one atom, orthogonal to the atomic
   ! orbitals, with an overlap eigenvalue below this fraction of the largest one are left out
   ! (canonical orthogonalisation); their integrals have rounding errors of about 1e-16/eigenvalue
   REAL(KIND=dp), PARAMETER, PRIVATE    :: one_centre_eigenvalue_threshold = 1.0E-8_dp

   ! of the orthonormal functions of one exponent range, combinations whose part outside the
   ! space of the steeper ranges has a norm squared below this are left out; at the rounding
   ! errors (about one_centre_eigenvalue_threshold) of the orthonormal functions (1e-6 left out
   ! parts of the atomic orbitals of 18 of the 32 atoms Rb-Bi in the core-valence basis sets)
   REAL(KIND=dp), PARAMETER, PRIVATE    :: steeper_range_dependence_threshold = 1.0E-8_dp

   ! in the crystal, combinations of the primitive Gaussians with an eigenvalue of the overlap
   ! matrix S(k) below the first limit are left out, those above the second one are kept
   ! completely, with a smooth transition in between (smooth_inverse_sqrt). Integrals of
   ! combinations with smaller eigenvalues are not accurate enough for the decoupling (W(k) with
   ! positive eigenvalues, spurious solutions; seen for AlSb). For a CdTe crystal with diffuse
   ! functions, a second limit of 1e-6 instead of 1e-7 changes the total energy by 2.4e-4 Hartree,
   ! limits of 1e-10 and 1e-8 change it by only 4e-6 Hartree. The limits do not depend on the
   ! largest eigenvalue, whose derivative would be needed for the forces
   REAL(KIND=dp), PARAMETER, PRIVATE    :: overlap_eigenvalue_left_out = 1.0E-8_dp, &
                                           overlap_eigenvalue_kept = 1.0E-7_dp

   ! combinations with a kinetic energy (Hartree) below the first limit have no small component
   ! σ·p χ, those above the second one the full one, with the same smooth transition. A kinetic
   ! energy that small belongs to the Bloch sum of diffuse functions at Γ that is close to a
   ! constant function, or is a rounding error, by which W(k) would be divided. Only the small
   ! component is left out, not the combination. Limits 100 times larger change band energies of
   ! an argon crystal by 0.002 meV
   REAL(KIND=dp), PARAMETER, PRIVATE    :: kinetic_energy_no_small_component = 1.0E-6_dp, &
                                           kinetic_energy_full_small_component = 1.0E-4_dp

   ! relative difference of two eigenvalues below which their divided difference is replaced by the
   ! mean of the two derivatives (scale_by_divided_differences): the difference of the functions
   ! would lose digits, the error of the mean is of second order in this number
   REAL(KIND=dp), PARAMETER, PRIVATE    :: equal_eigenvalues_difference = 1.0E-6_dp

   ! largest weight of an atomic orbital ϕ_μ outside the space of the primitive Gaussians,
   ! 1 - <ϕ_μ|P|ϕ_μ> with the projector P onto that space; the atomic orbitals are part of that
   ! space, so only rounding errors remain
   REAL(KIND=dp), PARAMETER, PRIVATE    :: max_weight_outside = 1.0E-5_dp

   ! the primitive Gaussians of every atom are split into exponent ranges ζ >= 2, 2 > ζ >= 0.5,
   ! 0.5 > ζ >= 0.15 and ζ < 0.15 bohr^-2, one DBCSR block each, so that pairs of steep functions of
   ! different atoms, without overlap, are not stored (ZnTe: 11 % of the elements of atom blocks)
   INTEGER, PARAMETER, PRIVATE          :: n_exponent_ranges = 4
   REAL(KIND=dp), DIMENSION(n_exponent_ranges - 1), PARAMETER, PRIVATE :: &
      exponent_range_bounds = [2.0_dp, 0.5_dp, 0.15_dp]

   ! an exponent less than this factor below the next steeper exponent of the same l is put into
   ! the range of that one, so that nearly equal exponents are orthonormalised together
   REAL(KIND=dp), PARAMETER, PRIVATE    :: near_exponent_ratio = 1.5_dp

   ! rows of the real-space matrices of the primitive Gaussians: S, T, V, W, Darwin term D and,
   ! for forces, the density matrix P̃; the first four are the matrices of the modified Dirac equation
   INTEGER, PARAMETER, PRIVATE          :: n_primitive_matrices = 5, n_dirac_matrices = 4, &
                                           darwin_row = 5, density_row = 6

   ! largest deviation of 2 N_i shift_i from an integer for a shifted k-point mesh that contains -k
   ! for every k (N_i: number of k-points in direction i)
   REAL(KIND=dp), PARAMETER, PRIVATE    :: kpoint_shift_threshold = 1.0E-10_dp

   ! X2C uses the k-point mesh of the SCF only when all lattice vectors [bohr] of its supercell N_1 a_1,
   ! N_2 a_2, N_3 a_3 are at least this long. Empirical error of the band energies between the k-points
   ! of the mesh, Ar with diffuse functions: up to 10 meV with 18 bohr, 1 meV with 26 bohr
   REAL(KIND=dp), PARAMETER, PRIVATE    :: min_supercell_vector = 25.0_dp

   ! complex n x n matrices (n primitive Gaussians in the cell) in memory at the same time for the
   ! decoupling and its derivative at one k-point, if no function is linearly dependent, and the
   ! share of the free memory that they may use; they set the size of the k-point groups
   REAL(KIND=dp), PARAMETER, PRIVATE    :: n_matrices_one_kpoint = 32.0_dp, &
                                           memory_share_one_kpoint = 0.05_dp

   ! k-points of each k-point group whose matrices S(k), T(k), V(k), W(k) are in memory at the same
   ! time: at least min_kp_in_memory, and more if the group has so many k-points that it would need
   ! more than max_fft_runs runs of the FFT. Each run transforms to all k-points of the mesh.
   INTEGER, PARAMETER, PRIVATE          :: min_kp_in_memory = 4, max_fft_runs = 8

   ! cells R whose blocks in the atomic orbitals are sent at the same time to their owners
   INTEGER, PARAMETER, PRIVATE          :: nimg_per_exchange = 16

   ! free memory (GB) of an MPI rank if the operating system does not tell it: about that of one
   ! core of a typical computer
   REAL(KIND=dp), PARAMETER, PRIVATE    :: memory_per_rank_if_unknown_GB = 2.0_dp

   COMPLEX(KIND=dp), PARAMETER, PRIVATE :: z_two = (2.0_dp, 0.0_dp)

   PUBLIC :: add_x2c_correction_to_kinetic_matrix

CONTAINS

! **************************************************************************************************
!> \brief Adds the X2C correction Δh_μν(R) to the kinetic energy matrix T_μν(R); with matrix_p
!>        also the derivatives of E = Σ_R Σ_μν P_μν(R) Δh_μν(R) with respect to the positions of
!>        the atoms and the cell to the forces and the virial. With DFT%SOC%METHOD X2C, the
!>        spin-orbit matrices L^α_μν(R), α = x, y, z, of the X2C Hamiltonian are computed in the
!>        same decoupling and stored in rel_control%x2c_spin_orbit_matrices, with the sign and
!>        storage of the spin-orbit matrices of the GTH pseudopotentials
!>        (V_SOC_xyz_from_pseudopotential).
!> \param qs_env ...
!> \param matrix_t kinetic energy matrix, one matrix per cell R
!> \param sab_nl symmetric neighbor list of the orbital basis that defines the blocks of matrix_t
!> \param matrix_p density matrix P_μν(R) (spin, cell R), spin 1 summed over the spins; forces
!>        and virial are computed when present
! **************************************************************************************************
   SUBROUTINE add_x2c_correction_to_kinetic_matrix(qs_env, matrix_t, sab_nl, matrix_p)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_t
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_p

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_x2c_correction_to_kinetic_matrix'

      INTEGER                                            :: handle, iblock_kind, nimg_prim, nkind
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: block_atom, block_kind
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: ao_size, block_size
      LOGICAL                                            :: calculate_forces, &
                                                            point_group_reduction_allowed, &
                                                            spin_orbit, symmetry_phases_missing, &
                                                            uses_scf_kpoints
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: contraction
      TYPE(dbcsr_distribution_type)                      :: block_dist
      TYPE(dbcsr_distribution_type), POINTER             :: dbcsr_dist
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: adjoint_rs, correction_rs, primitive_rs, &
                                                            spin_orbit_rs, w_so_rs
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: range_basis
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_x2c
      TYPE(rel_control_type), POINTER                    :: rel_control

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, nkind=nkind, dft_control=dft_control, rel_control=rel_control, &
                      dbcsr_dist=dbcsr_dist)
      calculate_forces = PRESENT(matrix_p)
      ! the spin-orbit matrices are computed with the kinetic energy matrix of the energy; the
      ! call for the forces (same positions of the atoms) leaves them as they are
      spin_orbit = dft_control%soc_method == soc_method_x2c .AND. .NOT. calculate_forces

      ! 1. uncontracted primitive Gaussians χ_p of every kind in exponent ranges and the
      !    contraction coefficients
      !
      !      ϕ_μ(r) = Σ_p C_pμ χ_p(r)
      !
      CALL primitive_basis_and_contraction(qs_env, range_basis, contraction)

      ! 2. DBCSR blocks of the χ_p, one per atom and exponent range, and the pairs (a, b, R) of
      !    blocks whose functions overlap (sab_x2c)
      !
      CALL x2c_blocks_and_neighbor_list(qs_env, sab_nl, range_basis, block_atom, block_kind, &
                                        block_size, block_dist, sab_x2c)

      ! 3. k-points of the decoupling: those of the SCF or a mesh of its own; Γ point only: k = 0,
      !    cells R summed in one matrix
      !
      NULLIFY (x2c_kpoints)
      nimg_prim = 1
      uses_scf_kpoints = .FALSE.
      symmetry_phases_missing = .FALSE.
      IF (dft_control%nimages > 1) THEN
         point_group_reduction_allowed = .NOT. (calculate_forces .OR. spin_orbit)
         CALL kpoints_of_x2c_decoupling(qs_env, sab_nl, SUM(block_size), &
                                        point_group_reduction_allowed, &
                                        x2c_kpoints, uses_scf_kpoints, &
                                        symmetry_phases_missing, nimg_prim)
      END IF

      ! 4. S_pq(R), T_pq(R), V_pq(R) and W_pq(R) = <∇χ_p|V|∇χ_q(R)> of the primitive Gaussians,
      !    V = Σ_A -Z_A erfc(α |r - R_A|)/|r - R_A| (screened nuclei), and the Darwin term of the
      !    smooth nuclear charges Z_A erf(α |r - R_A|)/|r - R_A| left out of V,
      !
      !      D_pq(R) = π/(2c^2) Σ_A Z_A (α^2/π)^(3/2) <χ_p|exp(-α^2 |r - R_A|^2)|χ_q(R)>,
      !
      !    with forces also the density matrix in the primitive Gaussians for the Darwin term,
      !
      !      P̃_pq(R) = Σ_μν C_pμ P_μν(R) C_qν,
      !
      !    for the spin-orbit matrices also, with the same integrals of V,
      !
      !      W^α_pq(R) = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q(R)>,   W^α_qp(-R) = -W^α_pq(R)
      !
      CALL create_x2c_matrices(block_dist, block_size, sab_x2c, x2c_kpoints, &
                               MERGE(density_row, n_primitive_matrices, calculate_forces), &
                               nimg_prim, primitive_rs)
      IF (spin_orbit) THEN
         CALL create_x2c_matrices(block_dist, block_size, sab_x2c, x2c_kpoints, 3, nimg_prim, &
                                  w_so_rs, dbcsr_type_antisymmetric)
         CALL primitive_matrices_real_space(qs_env, sab_x2c, range_basis, block_atom, block_kind, &
                                            x2c_kpoints, nimg_prim, primitive_rs, w_so_rs)
      ELSE
         CALL primitive_matrices_real_space(qs_env, sab_x2c, range_basis, block_atom, block_kind, &
                                            x2c_kpoints, nimg_prim, primitive_rs)
      END IF
      IF (calculate_forces) THEN
         CALL density_matrix_in_primitive_gaussians(qs_env, matrix_p, x2c_kpoints, nimg_prim, &
                                                    block_atom, block_kind, contraction, &
                                                    primitive_rs(density_row, :))
      END IF

      ! 5. Dirac equation at every k-point k of the mesh, contracted to the atomic orbitals,
      !
      !      Δh_μν(k) = Σ_pq C_pμ [h^X2C(k) - T(k) - V(k)]_pq C_qν,
      !      Δh_μν(R) = g_AB(R) Σ_k w_k e^(-ik·R) Δh_μν(k),
      !
      !    g_AB(R): shares of the cells R with the shortest distance of the atoms A and B,
      !
      !    with forces also the derivatives of E(k) = Re Tr[P(k) Δh(k)] with respect to
      !    M = S, T, V, W of the primitive Gaussians,
      !
      !      Ḡ^M_pq(R) = Σ_k w_k e^(-ik·R) ∂E(k)/∂M_qp(k),
      !
      !    for the spin-orbit matrices also, with B(k) = C_S(k) A^†(k) of the decoupling,
      !
      !      L̃^α_μν(k) = -Σ_pq C_pμ [B^†(k) W^α(k) B(k)]_pq C_qν/(4c^2),
      !      L̃^α_μν(R) = g_AB(R) Σ_k w_k e^(-ik·R) L̃^α_μν(k)
      !
      CALL dbcsr_get_info(matrix_t(1)%matrix, row_blk_size=ao_size)
      CALL create_x2c_matrices(dbcsr_dist, ao_size, sab_nl, x2c_kpoints, 1, nimg_prim, &
                               correction_rs)
      IF (symmetry_phases_missing) THEN
         CALL symmetry_phases_from_primitive_overlap(qs_env, x2c_kpoints, nimg_prim, sab_nl, &
                                                     primitive_rs(1, :), correction_rs, &
                                                     block_atom, block_kind, contraction)
      END IF
      IF (calculate_forces) THEN
         NULLIFY (adjoint_rs)
         CALL dbcsr_allocate_matrix_set(adjoint_rs, n_primitive_matrices, nimg_prim)
         IF (dft_control%nimages == 1) THEN
            CALL x2c_correction_gamma(qs_env, primitive_rs, block_atom, block_kind, contraction, &
                                      correction_rs, matrix_p, adjoint_rs)
         ELSE
            CALL x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, sab_x2c, primitive_rs, &
                                        block_atom, block_kind, contraction, correction_rs, &
                                        matrix_p, adjoint_rs)
         END IF
      ELSE IF (spin_orbit) THEN
         CALL create_x2c_matrices(dbcsr_dist, ao_size, sab_nl, x2c_kpoints, 3, nimg_prim, &
                                  spin_orbit_rs)
         IF (dft_control%nimages == 1) THEN
            CALL x2c_correction_gamma(qs_env, primitive_rs, block_atom, block_kind, contraction, &
                                      correction_rs, w_so_rs=w_so_rs, spin_orbit_rs=spin_orbit_rs)
         ELSE
            CALL x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, sab_x2c, primitive_rs, &
                                        block_atom, block_kind, contraction, correction_rs, &
                                        w_so_rs=w_so_rs, spin_orbit_rs=spin_orbit_rs)
         END IF
      ELSE
         IF (dft_control%nimages == 1) THEN
            CALL x2c_correction_gamma(qs_env, primitive_rs, block_atom, block_kind, contraction, &
                                      correction_rs)
         ELSE
            CALL x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, sab_x2c, primitive_rs, &
                                        block_atom, block_kind, contraction, correction_rs)
         END IF
      END IF

      ! 6. T_μν(R) += Σ_pq C_pμ D_pq(R) C_qν + Δh_μν(R)
      !
      CALL add_x2c_matrix_to_scf_cells(qs_env, x2c_kpoints, nimg_prim, &
                                       primitive_rs(darwin_row, :), matrix_t, block_atom, &
                                       block_kind, contraction)
      CALL add_x2c_matrix_to_scf_cells(qs_env, x2c_kpoints, nimg_prim, correction_rs(1, :), &
                                       matrix_t)

      ! 7. forces dE/dR_A = Σ_R Σ_pq Σ_M Ḡ^M_pq(R) ∂M_pq(R)/∂R_A, M = S, T, V, W, D, and virial
      !
      IF (calculate_forces) THEN
         CALL x2c_forces_and_virial(qs_env, range_basis, block_atom, block_kind, x2c_kpoints, &
                                    nimg_prim, sab_x2c, primitive_rs, adjoint_rs)
         CALL dbcsr_deallocate_matrix_set(adjoint_rs)
      END IF

      ! 8. screened-nuclear-spin-orbit factor f_μν for the two-electron spin-orbit terms,
      !
      !      L^α_μν(R) = f_μν L̃^α_μν(R)
      !
      IF (spin_orbit) THEN
         CALL screened_spin_orbit_matrices(qs_env, x2c_kpoints, nimg_prim, spin_orbit_rs, &
                                           matrix_t(1)%matrix, sab_nl, &
                                           rel_control%x2c_spin_orbit_matrices)
         CALL dbcsr_deallocate_matrix_set(w_so_rs)
         CALL dbcsr_deallocate_matrix_set(spin_orbit_rs)
      END IF

      CALL dbcsr_deallocate_matrix_set(primitive_rs)
      CALL dbcsr_deallocate_matrix_set(correction_rs)
      IF (.NOT. uses_scf_kpoints .AND. dft_control%nimages > 1) CALL kpoint_release(x2c_kpoints)
      CALL release_neighbor_list_sets(sab_x2c)
      CALL dbcsr_distribution_release(block_dist)
      DEALLOCATE (block_size)
      DO iblock_kind = 1, nkind*n_exponent_ranges
         CALL deallocate_gto_basis_set(range_basis(iblock_kind)%gto_basis_set)
      END DO

      CALL timestop(handle)

   END SUBROUTINE add_x2c_correction_to_kinetic_matrix

! **************************************************************************************************
!> \brief Primitive Gaussians χ_p of every kind in exponent ranges, orthonormalised in every range,
!>        and the contraction coefficients C_pμ of the orbital basis, ϕ_μ = Σ_p C_pμ χ_p, from
!>        the one-centre overlaps of all χ_p of the kind:
!>
!>          C = S_pp^-1 S_pμ
!>
!>        Block kind of the range r of a kind: (kind - 1) n_exponent_ranges + r.
!> \param qs_env ...
!> \param range_basis primitive basis of every block kind; not associated for an empty range
!> \param contraction C_pμ of every block kind, (χ_p of the range, ϕ_μ of the kind, block kind)
! **************************************************************************************************
   SUBROUTINE primitive_basis_and_contraction(qs_env, range_basis, contraction)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:), INTENT(OUT)                       :: range_basis
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: contraction

      INTEGER                                            :: first_kind, ikind, info, irange, isgf, &
                                                            jrange, nkind, nsgf_kind, nsgf_orb, &
                                                            nsgf_range
      INTEGER, DIMENSION(n_exponent_ranges)              :: first_row, last_row
      REAL(KIND=dp)                                      :: weight_outside
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: contraction_kind, s_orb_orb, s_p_orb, &
                                                            s_pp
      TYPE(all_potential_type), POINTER                  :: all_potential
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b, orb_basis
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, nkind=nkind, qs_kind_set=qs_kind_set, dft_control=dft_control)

      ALLOCATE (range_basis(nkind*n_exponent_ranges))
      nsgf_range = 0
      nsgf_orb = 0
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type="ORB", &
                          all_potential=all_potential)
         IF (.NOT. ASSOCIATED(all_potential)) THEN
            CPABORT("X2C needs an all-electron potential (POTENTIAL ALL) for every atom")
         END IF
         first_kind = (ikind - 1)*n_exponent_ranges
         CALL primitive_gaussians_in_exponent_ranges(orb_basis, &
                                                     dft_control%qs_control%eps_pgf_orb, &
                                                     range_basis(first_kind + 1:first_kind + &
                                                                 n_exponent_ranges))
         DO irange = 1, n_exponent_ranges
            basis_a => range_basis(first_kind + irange)%gto_basis_set
            IF (ASSOCIATED(basis_a)) nsgf_range = MAX(nsgf_range, basis_a%nsgf)
         END DO
         nsgf_orb = MAX(nsgf_orb, orb_basis%nsgf)
      END DO

      ALLOCATE (contraction(nsgf_range, nsgf_orb, nkind*n_exponent_ranges))
      contraction(:, :, :) = 0.0_dp
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type="ORB")
         first_kind = (ikind - 1)*n_exponent_ranges
         ! rows of the χ_p of every range among all χ_p of the kind
         nsgf_kind = 0
         DO irange = 1, n_exponent_ranges
            first_row(irange) = nsgf_kind + 1
            basis_a => range_basis(first_kind + irange)%gto_basis_set
            IF (ASSOCIATED(basis_a)) nsgf_kind = nsgf_kind + basis_a%nsgf
            last_row(irange) = nsgf_kind
         END DO
         nsgf_orb = orb_basis%nsgf
         ALLOCATE (s_pp(nsgf_kind, nsgf_kind), s_p_orb(nsgf_kind, nsgf_orb), &
                   s_orb_orb(nsgf_orb, nsgf_orb), contraction_kind(nsgf_kind, nsgf_orb))
         DO irange = 1, n_exponent_ranges
            basis_a => range_basis(first_kind + irange)%gto_basis_set
            IF (.NOT. ASSOCIATED(basis_a)) CYCLE
            DO jrange = 1, n_exponent_ranges
               basis_b => range_basis(first_kind + jrange)%gto_basis_set
               IF (.NOT. ASSOCIATED(basis_b)) CYCLE
               CALL one_centre_overlap(basis_a, basis_b, &
                                       s_pp(first_row(irange):last_row(irange), &
                                            first_row(jrange):last_row(jrange)))
            END DO
            CALL one_centre_overlap(basis_a, orb_basis, &
                                    s_p_orb(first_row(irange):last_row(irange), :))
         END DO
         CALL one_centre_overlap(orb_basis, orb_basis, s_orb_orb)
         ! C = S_pp^-1 S_pμ (Cholesky); S_pp is the unit matrix in every range
         contraction_kind(:, :) = s_p_orb(:, :)
         CALL dposv('U', nsgf_kind, nsgf_orb, s_pp, nsgf_kind, contraction_kind, nsgf_kind, info)
         CPASSERT(info == 0)
         ! weight of ϕ_μ outside the space of the χ_p: <ϕ_μ|ϕ_μ> - Σ_p S_pμ C_pμ
         DO isgf = 1, nsgf_orb
            weight_outside = s_orb_orb(isgf, isgf) - &
                             DOT_PRODUCT(s_p_orb(:, isgf), contraction_kind(:, isgf))
            IF (weight_outside > max_weight_outside*s_orb_orb(isgf, isgf)) THEN
               CPABORT("X2C: orbital outside its primitive Gaussians")
            END IF
         END DO
         DO irange = 1, n_exponent_ranges
            contraction(1:last_row(irange) - first_row(irange) + 1, 1:nsgf_orb, &
                        first_kind + irange) = &
               contraction_kind(first_row(irange):last_row(irange), :)
         END DO
         DEALLOCATE (s_pp, s_p_orb, s_orb_orb, contraction_kind)
      END DO

   END SUBROUTINE primitive_basis_and_contraction

! **************************************************************************************************
!> \brief Primitive Gaussians χ_p with the exponents of an orbital basis, one basis set per exponent
!>        range (exponent_range_bounds), each with one set per l and orthonormalised
!>        (orthonormalise_primitive_gaussians), the ranges from steep to diffuse. An exponent less
!>        than near_exponent_ratio below the next steeper exponent of the same l goes into the
!>        range of that one.
!> \param orb_basis orbital basis of one kind
!> \param eps_pgf_orb ...
!> \param range_basis primitive basis of every exponent range; not associated for an empty range
! **************************************************************************************************
   SUBROUTINE primitive_gaussians_in_exponent_ranges(orb_basis, eps_pgf_orb, range_basis)
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      REAL(KIND=dp), INTENT(IN)                          :: eps_pgf_orb
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(INOUT)                                   :: range_basis

      INTEGER                                            :: ipgf, irange, iset, n_in_range, nset
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: range_of_exponent
      TYPE(gto_basis_set_type), POINTER                  :: all_primitives, range_exponents

      ! all exponents of every l without duplicates, in descending order
      NULLIFY (all_primitives)
      CALL create_primitive_basis_set(orb_basis, all_primitives)
      nset = all_primitives%nset
      ALLOCATE (range_of_exponent(SIZE(all_primitives%zet, 1), nset))
      range_of_exponent(:, :) = 0
      DO iset = 1, nset
         DO ipgf = 1, all_primitives%npgf(iset)
            range_of_exponent(ipgf, iset) = 1 + COUNT(all_primitives%zet(ipgf, iset) < &
                                                      exponent_range_bounds)
            IF (ipgf == 1) CYCLE
            IF (all_primitives%zet(ipgf - 1, iset) < &
                near_exponent_ratio*all_primitives%zet(ipgf, iset)) THEN
               range_of_exponent(ipgf, iset) = range_of_exponent(ipgf - 1, iset)
            END IF
         END DO
      END DO

      ! the exponents of one range as input of create_primitive_basis_set
      DO irange = 1, n_exponent_ranges
         NULLIFY (range_basis(irange)%gto_basis_set)
         IF (.NOT. ANY(range_of_exponent == irange)) CYCLE
         NULLIFY (range_exponents)
         CALL allocate_gto_basis_set(range_exponents)
         range_exponents%name = orb_basis%name
         range_exponents%kind_radius = orb_basis%kind_radius
         range_exponents%short_kind_radius = orb_basis%short_kind_radius
         range_exponents%norm_type = orb_basis%norm_type
         range_exponents%nset = nset
         ALLOCATE (range_exponents%lmin(nset), range_exponents%lmax(nset), &
                   range_exponents%npgf(nset), &
                   range_exponents%zet(SIZE(all_primitives%zet, 1), nset))
         range_exponents%lmin(:) = all_primitives%lmin(:)
         range_exponents%lmax(:) = all_primitives%lmax(:)
         range_exponents%zet(:, :) = 0.0_dp
         DO iset = 1, nset
            n_in_range = 0
            DO ipgf = 1, all_primitives%npgf(iset)
               IF (range_of_exponent(ipgf, iset) /= irange) CYCLE
               n_in_range = n_in_range + 1
               range_exponents%zet(n_in_range, iset) = all_primitives%zet(ipgf, iset)
            END DO
            range_exponents%npgf(iset) = n_in_range
         END DO
         CALL create_primitive_basis_set(range_exponents, range_basis(irange)%gto_basis_set)
         CALL deallocate_gto_basis_set(range_exponents)
         CALL init_interaction_radii_orb_basis(range_basis(irange)%gto_basis_set, eps_pgf_orb)
         CALL orthonormalise_primitive_gaussians(range_basis(irange)%gto_basis_set, orb_basis, &
                                                 range_basis(1:irange - 1))
         ! all combinations nearly linearly dependent on the steeper ranges
         IF (range_basis(irange)%gto_basis_set%nsgf == 0) THEN
            CALL deallocate_gto_basis_set(range_basis(irange)%gto_basis_set)
         END IF
      END DO
      CALL deallocate_gto_basis_set(all_primitives)

   END SUBROUTINE primitive_gaussians_in_exponent_ranges

! **************************************************************************************************
!> \brief Replaces the spherical primitive Gaussians χ_p of every set (one l) of a primitive basis
!>        by orthonormal functions: the atomic orbitals ϕ_μ = Σ_p χ_p A_pμ of that l, and the
!>        combinations of the χ_p orthogonal to them. All are built from the well-conditioned
!>        combinations X of the χ_p (canonical orthogonalisation),
!>
!>          X = U λ^(-1/2),   S U = U λ,   λ_i > ε λ_max,
!>
!>          Y = X^T S A,   Y^T Y V = V g,   g_μ > ε g_max,   Y' = Y V g^(-1/2),
!>
!>          χ'_μ = Σ_p χ_p (X Y')_pμ,   χ'_i = Σ_p χ_p (X W)_pi,   (1 - Y' Y'^T) W = W,
!>
!>        S_pq: one-centre overlap of the χ_p of one m. Near-equal exponents make S nearly
!>        singular: a combination of the χ_p with overlap eigenvalue λ has coefficients λ^(-1/2),
!>        and its integrals lose the digits λ^(-1) (combinations down to 1e-14 gave rounding
!>        errors of 2e-4 in the one-centre overlap and split degenerate bands of CdTe). Y', W are
!>        orthonormal columns, so the χ' are orthonormal up to rounding errors ε_mach/ε; pieces of
!>        the atomic orbitals in a range with near-equal exponents can be nearly linearly
!>        dependent (ZnTe), and then orthonormalising them in the χ_p directly lost all digits.
!>        The functions of one range are orthonormal, those of different ranges are not; of the
!>        χ'_i only the combinations far enough from the functions χ''_j of the steeper ranges of
!>        the same l are kept (otherwise the one-centre overlap of all ranges is nearly singular),
!>
!>          (1 - B S''^(-1) B^T) V = V κ,   B_ij = <χ'_i|χ''_j>,   S''_jk = <χ''_j|χ''_k>,
!>
!>        new χ'_i = Σ_j χ'_j V_ji for κ_i > ε'; they stay combinations of the χ_p of this range.
!>        The transformation does not depend on the positions of the atoms, so forces and stress
!>        need no derivative of it. Changes the spherical coefficients scon and sphi and the
!>        numbering of the spherical functions; the Cartesian data stay those of the primitives.
!> \param basis primitive basis of one exponent range, one set per l, one shell per primitive
!> \param orb_basis orbital basis of the same atom
!> \param steeper_ranges orthonormalised bases of the steeper exponent ranges of the same atom (not
!>        associated: empty range)
! **************************************************************************************************
   SUBROUTINE orthonormalise_primitive_gaussians(basis, orb_basis, steeper_ranges)
      TYPE(gto_basis_set_type), POINTER                  :: basis, orb_basis
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: steeper_ranges

      INTEGER                                            :: first_old, i, info, iset, ishell, j, &
                                                            jrange, krange, m, n_ao, n_complement, &
                                                            n_orthonormal, n_steeper, nkeep, npgf, &
                                                            nsgf, nso_l
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_col, steeper_col
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ao_eigenvalues, eigenvalues
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: ao_coefficients, ao_in_canonical, b_steeper, &
         canonical, coefficients, eigenvectors, gram, orthonormal, s_l, s_p_steeper, s_pp, &
         s_steeper, s_steeper_l, x_steeper
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: scon, sphi

      ALLOCATE (s_pp(basis%nsgf, basis%nsgf))
      CALL one_centre_overlap(basis, basis, s_pp)

      ! overlaps with and among the functions of the steeper ranges, columns range after range
      ALLOCATE (first_col(SIZE(steeper_ranges) + 1))
      first_col(1) = 1
      DO jrange = 1, SIZE(steeper_ranges)
         first_col(jrange + 1) = first_col(jrange)
         IF (ASSOCIATED(steeper_ranges(jrange)%gto_basis_set)) THEN
            first_col(jrange + 1) = first_col(jrange) + steeper_ranges(jrange)%gto_basis_set%nsgf
         END IF
      END DO
      ALLOCATE (s_p_steeper(basis%nsgf, first_col(SIZE(steeper_ranges) + 1) - 1), &
                s_steeper(first_col(SIZE(steeper_ranges) + 1) - 1, &
                          first_col(SIZE(steeper_ranges) + 1) - 1), &
                steeper_col(first_col(SIZE(steeper_ranges) + 1) - 1))
      DO jrange = 1, SIZE(steeper_ranges)
         IF (.NOT. ASSOCIATED(steeper_ranges(jrange)%gto_basis_set)) CYCLE
         CALL one_centre_overlap(basis, steeper_ranges(jrange)%gto_basis_set, &
                                 s_p_steeper(:, first_col(jrange):first_col(jrange + 1) - 1))
         DO krange = 1, SIZE(steeper_ranges)
            IF (.NOT. ASSOCIATED(steeper_ranges(krange)%gto_basis_set)) CYCLE
            CALL one_centre_overlap(steeper_ranges(jrange)%gto_basis_set, &
                                    steeper_ranges(krange)%gto_basis_set, &
                                    s_steeper(first_col(jrange):first_col(jrange + 1) - 1, &
                                              first_col(krange):first_col(krange + 1) - 1))
         END DO
      END DO
      ALLOCATE (scon(SIZE(basis%scon, 1), basis%nsgf), sphi(SIZE(basis%sphi, 1), basis%nsgf))
      scon(:, :) = 0.0_dp
      sphi(:, :) = 0.0_dp
      nsgf = 0
      DO iset = 1, basis%nset
         npgf = basis%npgf(iset)
         ! l without exponents in this range
         IF (npgf == 0) CYCLE
         nso_l = nso(basis%lmax(iset))
         first_old = basis%first_sgf(1, iset)
         ALLOCATE (s_l(npgf, npgf), coefficients(npgf, npgf))
         s_l(:, :) = s_pp(first_old:first_old + (npgf - 1)*nso_l:nso_l, &
                          first_old:first_old + (npgf - 1)*nso_l:nso_l)

         ! atomic orbitals A' = A V g^(-1/2), A^T S A V = V g, g_μ > ε g_max
         CALL atomic_orbitals_in_primitive_gaussians(basis, iset, orb_basis, ao_coefficients)
         n_ao = SIZE(ao_coefficients, 2)
         ALLOCATE (gram(n_ao, n_ao), ao_eigenvalues(n_ao))
         gram(:, :) = MATMUL(TRANSPOSE(ao_coefficients), MATMUL(s_l, ao_coefficients))
         CALL diamat_all(gram, ao_eigenvalues)
         nkeep = COUNT(ao_eigenvalues > one_centre_eigenvalue_threshold*ao_eigenvalues(n_ao))
         DO i = 1, nkeep
            j = n_ao - nkeep + i
            coefficients(:, i) = MATMUL(ao_coefficients, gram(:, j))/SQRT(ao_eigenvalues(j))
         END DO
         n_ao = nkeep

         ! well-conditioned combinations X = U λ^(-1/2) of the χ_p, S U = U λ, λ > ε λ_max
         ALLOCATE (eigenvectors(npgf, npgf), eigenvalues(npgf))
         eigenvectors(:, :) = s_l
         CALL diamat_all(eigenvectors, eigenvalues)
         n_orthonormal = COUNT(eigenvalues > one_centre_eigenvalue_threshold*eigenvalues(npgf))
         ALLOCATE (canonical(npgf, n_orthonormal))
         DO i = 1, n_orthonormal
            j = npgf - n_orthonormal + i
            canonical(:, i) = eigenvectors(:, j)/SQRT(eigenvalues(j))
         END DO

         ! the combinations X W orthogonal to the atomic orbitals: Y = X^T S A' orthonormalised
         ! to Y', W = eigenvectors of 1 - Y' Y'^T with eigenvalue 1
         ALLOCATE (ao_in_canonical(n_orthonormal, n_ao), orthonormal(n_orthonormal, n_orthonormal))
         ao_in_canonical(:, :) = MATMUL(TRANSPOSE(canonical), MATMUL(s_l, coefficients(:, 1:n_ao)))
         ! no atomic orbital of this l has a nonzero coefficient in this range: all X are kept
         nkeep = 0
         IF (n_ao > 0) THEN
            gram(1:n_ao, 1:n_ao) = MATMUL(TRANSPOSE(ao_in_canonical), ao_in_canonical)
            CALL diamat_all(gram(1:n_ao, 1:n_ao), ao_eigenvalues(1:n_ao))
            nkeep = MIN(COUNT(ao_eigenvalues(1:n_ao) > 0.5_dp), n_orthonormal)
            DO i = 1, nkeep
               j = n_ao - nkeep + i
               orthonormal(:, i) = MATMUL(ao_in_canonical, gram(1:n_ao, j))/SQRT(ao_eigenvalues(j))
            END DO
         END IF
         eigenvectors(1:n_orthonormal, 1:n_orthonormal) = &
            -MATMUL(orthonormal(:, 1:nkeep), TRANSPOSE(orthonormal(:, 1:nkeep)))
         DO i = 1, n_orthonormal
            eigenvectors(i, i) = eigenvectors(i, i) + 1.0_dp
         END DO
         CALL diamat_all(eigenvectors(1:n_orthonormal, 1:n_orthonormal), &
                         eigenvalues(1:n_orthonormal))
         n_complement = MIN(n_orthonormal - nkeep, npgf - n_ao)
         coefficients(:, n_ao + 1:n_ao + n_complement) = &
            MATMUL(canonical, eigenvectors(1:n_orthonormal, &
                                           n_orthonormal - n_complement + 1:n_orthonormal))
         nkeep = n_ao + n_complement
         DEALLOCATE (ao_coefficients, ao_in_canonical, gram, ao_eigenvalues, orthonormal, &
                     canonical, eigenvectors)

         ! first m of the functions χ''_j of the steeper ranges with this l
         n_steeper = 0
         DO jrange = 1, SIZE(steeper_ranges)
            IF (.NOT. ASSOCIATED(steeper_ranges(jrange)%gto_basis_set)) CYCLE
            DO ishell = 1, steeper_ranges(jrange)%gto_basis_set%nshell(iset)
               n_steeper = n_steeper + 1
               steeper_col(n_steeper) = first_col(jrange) - 1 + &
                                        steeper_ranges(jrange)%gto_basis_set%first_sgf(ishell, iset)
            END DO
         END DO
         ! κ_i > ε of 1 - B S''^(-1) B^T
         IF (n_steeper > 0 .AND. nkeep > 0) THEN
            ALLOCATE (b_steeper(nkeep, n_steeper), s_steeper_l(n_steeper, n_steeper), &
                      x_steeper(n_steeper, nkeep))
            b_steeper(:, :) = MATMUL(TRANSPOSE(coefficients(:, 1:nkeep)), &
                                     s_p_steeper(first_old:first_old + (npgf - 1)*nso_l:nso_l, &
                                                 steeper_col(1:n_steeper)))
            s_steeper_l(:, :) = s_steeper(steeper_col(1:n_steeper), steeper_col(1:n_steeper))
            x_steeper(:, :) = TRANSPOSE(b_steeper)
            CALL dposv('U', n_steeper, nkeep, s_steeper_l, n_steeper, x_steeper, n_steeper, info)
            CPASSERT(info == 0)
            DEALLOCATE (eigenvalues)
            ALLOCATE (gram(nkeep, nkeep), eigenvalues(nkeep))
            gram(:, :) = -MATMUL(b_steeper, x_steeper)
            DO i = 1, nkeep
               gram(i, i) = gram(i, i) + 1.0_dp
            END DO
            CALL diamat_all(gram, eigenvalues)
            n_complement = COUNT(eigenvalues > steeper_range_dependence_threshold)
            coefficients(:, 1:n_complement) = MATMUL(coefficients(:, 1:nkeep), &
                                                     gram(:, nkeep - n_complement + 1:nkeep))
            nkeep = n_complement
            DEALLOCATE (b_steeper, s_steeper_l, x_steeper, gram)
            ! no function of this l left in this range
            IF (nkeep == 0) basis%npgf(iset) = 0
         END IF

         DO ishell = 1, nkeep
            DO m = 1, nso_l
               scon(:, nsgf + m) = MATMUL(basis%scon(:, first_old + m - 1: &
                                                     first_old + (npgf - 1)*nso_l + m - 1:nso_l), &
                                          coefficients(:, ishell))
               sphi(:, nsgf + m) = MATMUL(basis%sphi(:, first_old + m - 1: &
                                                     first_old + (npgf - 1)*nso_l + m - 1:nso_l), &
                                          coefficients(:, ishell))
            END DO
            basis%first_sgf(ishell, iset) = nsgf + 1
            nsgf = nsgf + nso_l
            basis%last_sgf(ishell, iset) = nsgf
         END DO
         basis%nshell(iset) = nkeep
         basis%nsgf_set(iset) = nkeep*nso_l
         DEALLOCATE (s_l, coefficients, eigenvalues)
      END DO
      basis%nsgf = nsgf
      DEALLOCATE (basis%scon, basis%sphi, s_pp, s_p_steeper, s_steeper, first_col, steeper_col)
      ALLOCATE (basis%scon(SIZE(scon, 1), nsgf), basis%sphi(SIZE(sphi, 1), nsgf))
      basis%scon(:, :) = scon(:, 1:nsgf)
      basis%sphi(:, :) = sphi(:, 1:nsgf)
      DEALLOCATE (scon, sphi)

   END SUBROUTINE orthonormalise_primitive_gaussians

! **************************************************************************************************
!> \brief Coefficients of the atomic orbitals of one l in the primitive Gaussians of that l on the
!>        same atom, ϕ_μ = Σ_p χ_p A_pμ, one column per shell of the orbital basis. The χ_p have
!>        the exponents of the ϕ_μ (create_primitive_basis_set), so A_pμ is the ratio of the
!>        Cartesian coefficients of ϕ_μ and χ_p (first m) at the exponent of χ_p; the exponents of
!>        ϕ_μ outside the range of the χ_p are left out.
!> \param basis primitive basis of one exponent range, one set per l, one shell per primitive, not
!>        yet orthonormalised
!> \param iset set of the primitive basis (its l)
!> \param orb_basis orbital basis of the same atom
!> \param ao_coefficients A_pμ
! **************************************************************************************************
   SUBROUTINE atomic_orbitals_in_primitive_gaussians(basis, iset, orb_basis, ao_coefficients)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      INTEGER, INTENT(IN)                                :: iset
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: ao_coefficients

      INTEGER                                            :: ipgf, ishell, jset, l, n_ao, nco_l, &
                                                            nco_set, p, row_orb, row_prim, &
                                                            sgf_orb, sgf_prim
      REAL(KIND=dp), DIMENSION(:), POINTER               :: cartesian_prim

      l = basis%lmax(iset)
      nco_l = ncoset(l) - ncoset(l - 1)
      n_ao = 0
      DO jset = 1, orb_basis%nset
         n_ao = n_ao + COUNT(orb_basis%l(1:orb_basis%nshell(jset), jset) == l)
      END DO
      ALLOCATE (ao_coefficients(basis%npgf(iset), n_ao))
      ao_coefficients(:, :) = 0.0_dp
      n_ao = 0
      DO jset = 1, orb_basis%nset
         nco_set = ncoset(orb_basis%lmax(jset)) - ncoset(orb_basis%lmin(jset) - 1)
         DO ishell = 1, orb_basis%nshell(jset)
            IF (orb_basis%l(ishell, jset) /= l) CYCLE
            n_ao = n_ao + 1
            sgf_orb = orb_basis%first_sgf(ishell, jset)
            DO ipgf = 1, orb_basis%npgf(jset)
               p = MINLOC(ABS(basis%zet(1:basis%npgf(iset), iset) - orb_basis%zet(ipgf, jset)), 1)
               ! exponent of another range (tolerance of create_primitive_basis_set)
               IF (ABS(basis%zet(p, iset) - orb_basis%zet(ipgf, jset)) > 1.0E-6_dp) CYCLE
               row_orb = (ipgf - 1)*nco_set + ncoset(l - 1) - ncoset(orb_basis%lmin(jset) - 1)
               row_prim = (p - 1)*nco_l
               sgf_prim = basis%first_sgf(p, iset)
               cartesian_prim => basis%scon(row_prim + 1:row_prim + nco_l, sgf_prim)
               ao_coefficients(p, n_ao) = ao_coefficients(p, n_ao) + &
                                          DOT_PRODUCT(orb_basis%scon(row_orb + 1:row_orb + nco_l, &
                                                                     sgf_orb), cartesian_prim)/ &
                                          DOT_PRODUCT(cartesian_prim, cartesian_prim)
            END DO
         END DO
      END DO

   END SUBROUTINE atomic_orbitals_in_primitive_gaussians

! **************************************************************************************************
!> \brief Overlap <χ_a|χ_b> of two basis sets on the same atom, spherical functions.
!> \param basis_a ...
!> \param basis_b ...
!> \param s_ab overlap, nsgf(a) x nsgf(b)
! **************************************************************************************************
   SUBROUTINE one_centre_overlap(basis_a, basis_b, s_ab)
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: s_ab

      INTEGER                                            :: iset, jset, ncoa, ncob, sgfa, sgfb
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: sab_cart

      CALL init_orbital_pointers(MAX(MAXVAL(basis_a%lmax), MAXVAL(basis_b%lmax)) + 1)
      DO iset = 1, basis_a%nset
         IF (basis_a%npgf(iset) == 0) CYCLE
         ncoa = basis_a%npgf(iset)*(ncoset(basis_a%lmax(iset)) - ncoset(basis_a%lmin(iset) - 1))
         sgfa = basis_a%first_sgf(1, iset)
         DO jset = 1, basis_b%nset
            IF (basis_b%npgf(jset) == 0) CYCLE
            ncob = basis_b%npgf(jset)*(ncoset(basis_b%lmax(jset)) - ncoset(basis_b%lmin(jset) - 1))
            sgfb = basis_b%first_sgf(1, jset)
            ALLOCATE (sab_cart(ncoa, ncob))
            CALL overlap_ab(basis_a%lmax(iset), basis_a%lmin(iset), basis_a%npgf(iset), &
                            basis_a%pgf_radius(:, iset), basis_a%zet(:, iset), &
                            basis_b%lmax(jset), basis_b%lmin(jset), basis_b%npgf(jset), &
                            basis_b%pgf_radius(:, jset), basis_b%zet(:, jset), &
                            [0.0_dp, 0.0_dp, 0.0_dp], sab=sab_cart)
            s_ab(sgfa:sgfa + basis_a%nsgf_set(iset) - 1, sgfb:sgfb + basis_b%nsgf_set(jset) - 1) = &
               MATMUL(TRANSPOSE(basis_a%scon(1:ncoa, sgfa:sgfa + basis_a%nsgf_set(iset) - 1)), &
                      MATMUL(sab_cart, &
                             basis_b%scon(1:ncob, sgfb:sgfb + basis_b%nsgf_set(jset) - 1)))
            DEALLOCATE (sab_cart)
         END DO
      END DO

   END SUBROUTINE one_centre_overlap

! **************************************************************************************************
!> \brief K-points of the X2C decoupling: the k-points and k-point groups of the SCF themselves. Own
!>        k-points are needed in two cases:
!>        - SCF k-points reduced by the point group, with forces or spin-orbit matrices: these
!>          matrices are not rotated, so the same mesh is used without the reduction.
!>        - SCF k-points from which Δh(R) cannot be computed: a list (GENERAL), a shifted mesh
!>          (MACDONALD) without -k for every k, for which the sum over the k-points does not give
!>          the real Δh(R), or a coarse mesh, with a supercell too small for Δh(R), so that the
!>          energies between the k-points would be wrong. The Γ-centred mesh N_i = 2 max|R_i| + 1 is
!>          used, which covers all cells R of the neighbor list once.
!>        The k-point groups of own k-points are as small as the free memory allows.
!> \param qs_env ...
!> \param sab_nl neighbor list of the atomic orbitals
!> \param nprim number of primitive Gaussians in the cell
!> \param point_group_reduction_allowed k-points reduced by the point group can be used
!> \param x2c_kpoints k-points of the decoupling
!> \param uses_scf_kpoints x2c_kpoints are the k-points of the SCF, not own ones to be released
!> \param symmetry_phases_missing x2c_kpoints are reduced by the point group and their phases are not
!>        yet computed
!> \param nimg number of cells R
! **************************************************************************************************
   SUBROUTINE kpoints_of_x2c_decoupling(qs_env, sab_nl, nprim, point_group_reduction_allowed, &
                                        x2c_kpoints, uses_scf_kpoints, &
                                        symmetry_phases_missing, nimg)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      INTEGER, INTENT(IN)                                :: nprim
      LOGICAL, INTENT(IN)                                :: point_group_reduction_allowed
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      LOGICAL, INTENT(OUT)                               :: uses_scf_kpoints, symmetry_phases_missing
      INTEGER, INTENT(OUT)                               :: nimg

      INTEGER                                            :: group_size, i, ik, j, k, unit_nr
      INTEGER, DIMENSION(3)                              :: cell, max_cell, max_multiple, mesh, &
                                                            periodic
      LOGICAL                                            :: scf_mesh_sufficient, spatially_reduced
      REAL(KIND=dp)                                      :: available_GB, memory_kpoint_GB
      REAL(KIND=dp), DIMENSION(3)                        :: supercell_vector, twice_shift
      TYPE(cell_type), POINTER                           :: cell_ptr
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: scf_kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL get_qs_env(qs_env, particle_set=particle_set, cell=cell_ptr, para_env=para_env, &
                      blacs_env=blacs_env, kpoints=scf_kpoints, dft_control=dft_control)

      twice_shift(:) = 2.0_dp*scf_kpoints%nkp_grid(:)*scf_kpoints%kp_shift(:)
      scf_mesh_sufficient = scf_kpoints%kp_scheme /= "GENERAL" .AND. &
                            ALL(ABS(twice_shift - ANINT(twice_shift)) < kpoint_shift_threshold)
      IF (scf_mesh_sufficient) THEN
         CALL get_cell(cell_ptr, periodic=periodic)
         mesh(:) = kpoint_grid_shape(scf_kpoints)
         ! a supercell vector r = Σ_i n_i mesh_i a_i has n_i = b_i·r/mesh_i with the rows b_i of h_inv,
         ! so that |n_i| <= |b_i| |r|/mesh_i
         DO i = 1, 3
            max_multiple(i) = periodic(i)*INT(NORM2(cell_ptr%h_inv(i, :))*min_supercell_vector/mesh(i))
         END DO
         DO i = -max_multiple(1), max_multiple(1)
            DO j = -max_multiple(2), max_multiple(2)
               DO k = -max_multiple(3), max_multiple(3)
                  IF (ALL([i, j, k] == 0)) CYCLE
                  supercell_vector(:) = MATMUL(cell_ptr%hmat, REAL([i, j, k]*mesh, KIND=dp))
                  IF (NORM2(supercell_vector) < min_supercell_vector) scf_mesh_sufficient = .FALSE.
               END DO
            END DO
         END DO
      END IF
      spatially_reduced = .FALSE.
      DO ik = 1, scf_kpoints%nkp
         IF (scf_kpoints%kp_sym(ik)%kpoint_sym%apply_symmetry) spatially_reduced = .TRUE.
      END DO

      uses_scf_kpoints = scf_mesh_sufficient .AND. &
                         (point_group_reduction_allowed .OR. .NOT. spatially_reduced)
      symmetry_phases_missing = uses_scf_kpoints .AND. spatially_reduced .AND. &
                                .NOT. scf_kpoints%phases_calibrated
      IF (uses_scf_kpoints) THEN
         x2c_kpoints => scf_kpoints
         nimg = dft_control%nimages
      ELSE
         CALL kpoint_create(x2c_kpoints)
         IF (scf_mesh_sufficient) THEN
            x2c_kpoints%kp_scheme = scf_kpoints%kp_scheme
            x2c_kpoints%nkp_grid(:) = scf_kpoints%nkp_grid(:)
            x2c_kpoints%kp_shift(:) = scf_kpoints%kp_shift(:)
            x2c_kpoints%gamma_centered = scf_kpoints%gamma_centered
            x2c_kpoints%full_grid = scf_kpoints%full_grid
         ELSE
            CALL cp_warn(__LOCATION__, &
                         "The k-points of the SCF are a list, a shifted mesh without -k for "// &
                         "every k or a coarse mesh. X2C uses a mesh of its own, which can be slow.")
            max_cell(:) = 0
            CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
            DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
               CALL get_iterator_info(nl_iterator, cell=cell)
               max_cell(:) = MAX(max_cell(:), ABS(cell(:)))
            END DO
            CALL neighbor_list_iterator_release(nl_iterator)
            CALL para_env%max(max_cell)
            x2c_kpoints%kp_scheme = "MONKHORST-PACK"
            x2c_kpoints%nkp_grid(:) = 2*max_cell(:) + 1
         END IF
         ! R <-> k by FFT: with many k-points and groups, GEMM needs much more memory (ZnO 4x4x4:
         ! 955 instead of 277 GB per node)
         x2c_kpoints%rskp_transform = rskp_backend_fft
         CALL kpoint_initialize(x2c_kpoints, particle_set, cell_ptr)
         ! smallest k-point groups in which the work matrices of one k-point fit into their share of
         ! the free memory, otherwise one group: diagonalising one matrix on many MPI ranks is
         ! slower than diagonalising many matrices on few ranks each
         memory_kpoint_GB = n_matrices_one_kpoint*complex_bytes*REAL(nprim, dp)**2/bytes_per_GB
         CALL mp_mem_avail_per_rank_GB(para_env, available_GB)
         ! 0: the operating system does not tell the free memory
         IF (available_GB <= 0.0_dp) available_GB = memory_per_rank_if_unknown_GB
         DO group_size = 1, para_env%num_pe - 1
            IF (MOD(para_env%num_pe, group_size) /= 0) CYCLE
            IF (para_env%num_pe/group_size > x2c_kpoints%nkp) CYCLE
            IF (memory_kpoint_GB/group_size <= memory_share_one_kpoint*available_GB) EXIT
         END DO
         x2c_kpoints%parallel_group_size = group_size
         CALL kpoint_env_initialize(x2c_kpoints, para_env, blacs_env)
         CALL cp_blacs_env_create(x2c_kpoints%blacs_env, x2c_kpoints%para_env_kp)
         CALL kpoint_init_cell_index(x2c_kpoints, sab_nl, para_env, nimg)
      END IF

      unit_nr = cp_logger_get_default_io_unit()
      IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T66,3I5,/,(T3,A,T71,I10))') &
         "X2C| K-point mesh of the decoupling", kpoint_grid_shape(x2c_kpoints), &
         "X2C| Number of k-points of the decoupling", x2c_kpoints%nkp, &
         "X2C| MPI ranks per k-point group of the decoupling", x2c_kpoints%para_env_kp%num_pe

   END SUBROUTINE kpoints_of_x2c_decoupling

! **************************************************************************************************
!> \brief Bloch phases of the crystal symmetry operations of the SCF k-points from the overlap matrix
!>
!>          S_μν(R) = Σ_pq C_pμ S_pq(R) C_qν,
!>
!>        because S_μν(R) of the SCF is not yet stored when the kinetic energy is computed.
!> \param qs_env ...
!> \param scf_kpoints k-points of the SCF; the phases are stored here
!> \param nimg number of cells R
!> \param sab_nl neighbor list of the atomic orbitals
!> \param primitive_overlap S_pq(R)
!> \param matrix_ao matrices of the atomic orbitals in all cells R, as template
!> \param block_atom atom of every block of the primitive Gaussians
!> \param block_kind block kind of every block of the primitive Gaussians
!> \param contraction C_pμ of every block kind
! **************************************************************************************************
   SUBROUTINE symmetry_phases_from_primitive_overlap(qs_env, scf_kpoints, nimg, sab_nl, &
                                                     primitive_overlap, matrix_ao, block_atom, &
                                                     block_kind, contraction)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: scf_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: primitive_overlap
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ao
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_atom, block_kind
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: contraction

      INTEGER                                            :: img
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: overlap_rs
      TYPE(dbcsr_type), POINTER                          :: template

      NULLIFY (overlap_rs)
      CALL dbcsr_allocate_matrix_set(overlap_rs, 1, nimg)
      DO img = 1, nimg
         ALLOCATE (overlap_rs(1, img)%matrix)
         CALL dbcsr_copy(overlap_rs(1, img)%matrix, matrix_ao(1, img)%matrix)
      END DO
      CALL add_x2c_matrix_to_scf_cells(qs_env, scf_kpoints, nimg, primitive_overlap, &
                                       overlap_rs(1, :), block_atom, block_kind, contraction)
      template => overlap_rs(1, 1)%matrix
      CALL calibrate_symmetry_phases(scf_kpoints, overlap_rs, template, sab_nl, &
                                     scf_kpoints%cell_to_index)
      CALL dbcsr_deallocate_matrix_set(overlap_rs)

   END SUBROUTINE symmetry_phases_from_primitive_overlap

! **************************************************************************************************
!> \brief DBCSR blocks of the primitive Gaussians: one block per atom and non-empty exponent range
!>        (the blocks of one atom consecutive, the atoms in order), distributed as the atoms; and
!>        the neighbor list of the block pairs (a, b, R): those of the atom pairs (A, B, R) of the
!>        orbital neighbor list with |R_B + R - R_A| <= r_a + r_b (r: radius of the range basis),
!>        of one atom only a <= b. Every rank keeps the pairs of the blocks it owns (DBCSR stores
!>        the blocks of symmetric matrices by the block numbers, not by the atoms). The list sets
!>        are those of the block kinds, (kind - 1) n_exponent_ranges + range.
!> \param qs_env ...
!> \param sab_nl symmetric neighbor list of the orbital basis
!> \param range_basis primitive basis of every block kind
!> \param block_atom atom of every block
!> \param block_kind block kind of every block
!> \param block_size number of primitive Gaussians of every block
!> \param block_dist distribution of the blocks
!> \param sab_x2c symmetric neighbor list of the block pairs
! **************************************************************************************************
   SUBROUTINE x2c_blocks_and_neighbor_list(qs_env, sab_nl, range_basis, block_atom, block_kind, &
                                           block_size, block_dist, sab_x2c)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: range_basis
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: block_atom, block_kind
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: block_size
      TYPE(dbcsr_distribution_type), INTENT(OUT)         :: block_dist
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_x2c

      INTEGER                                            :: iatom, ibk, iblock, ikind, ipair_cell, &
                                                            irange, jatom, jbk, jblock, jkind, &
                                                            jrange, natom, nbk, nblock, nkind, &
                                                            owner
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: atom_range_block, pair_atoms_cell
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_dist, row_dist
      INTEGER, DIMENSION(:), POINTER                     :: atom_col_dist, atom_row_dist
      LOGICAL                                            :: do_symmetric
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: pair_rab
      TYPE(dbcsr_distribution_type), POINTER             :: dbcsr_dist
      TYPE(dbcsr_type)                                   :: block_owners
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_p_type), ALLOCATABLE, &
         DIMENSION(:, :)                                 :: block_list
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL get_qs_env(qs_env, natom=natom, nkind=nkind, particle_set=particle_set, &
                      dbcsr_dist=dbcsr_dist, para_env=para_env)
      CALL get_neighbor_list_set_p(neighbor_list_sets=sab_nl, symmetric=do_symmetric)
      CPASSERT(do_symmetric)
      nbk = nkind*n_exponent_ranges

      ! the blocks of the non-empty ranges of every atom
      ALLOCATE (atom_range_block(n_exponent_ranges, natom))
      atom_range_block(:, :) = 0
      nblock = 0
      DO iatom = 1, natom
         ikind = particle_set(iatom)%atomic_kind%kind_number
         DO irange = 1, n_exponent_ranges
            IF (.NOT. ASSOCIATED(range_basis((ikind - 1)*n_exponent_ranges + irange)% &
                                 gto_basis_set)) CYCLE
            nblock = nblock + 1
            atom_range_block(irange, iatom) = nblock
         END DO
      END DO
      ALLOCATE (block_atom(nblock), block_kind(nblock), block_size(nblock))
      DO iatom = 1, natom
         ikind = particle_set(iatom)%atomic_kind%kind_number
         DO irange = 1, n_exponent_ranges
            iblock = atom_range_block(irange, iatom)
            IF (iblock == 0) CYCLE
            block_atom(iblock) = iatom
            block_kind(iblock) = (ikind - 1)*n_exponent_ranges + irange
            block_size(iblock) = range_basis(block_kind(iblock))%gto_basis_set%nsgf
         END DO
      END DO

      ! every block on the process row and column of its atom
      CALL dbcsr_distribution_get(dbcsr_dist, row_dist=atom_row_dist, col_dist=atom_col_dist)
      ALLOCATE (row_dist(nblock), col_dist(nblock))
      row_dist(:) = atom_row_dist(block_atom(:))
      col_dist(:) = atom_col_dist(block_atom(:))
      CALL dbcsr_distribution_new(block_dist, template=dbcsr_dist, row_dist=row_dist, &
                                  col_dist=col_dist, reuse_arrays=.TRUE.)
      ! matrix without blocks, only for the owners of the blocks
      CALL dbcsr_create(block_owners, "X2C block owners", block_dist, dbcsr_type_symmetric, &
                        block_size, block_size)

      ! block pairs of the atom pairs (A, B, R) of all ranks whose blocks this rank owns; one list
      ! per block a and block kind of b
      CALL neighbor_list_pairs_on_all_ranks(sab_nl, para_env, pair_atoms_cell, pair_rab)
      ALLOCATE (sab_x2c(nbk*nbk), block_list(nblock, nbk))
      DO ibk = 1, nbk*nbk
         CALL allocate_neighbor_list_set(sab_x2c(ibk)%neighbor_list_set, symmetric=.TRUE.)
      END DO
      DO ipair_cell = 1, SIZE(pair_rab, 2)
         iatom = pair_atoms_cell(1, ipair_cell)
         jatom = pair_atoms_cell(2, ipair_cell)
         ikind = particle_set(iatom)%atomic_kind%kind_number
         jkind = particle_set(jatom)%atomic_kind%kind_number
         DO irange = 1, n_exponent_ranges
            iblock = atom_range_block(irange, iatom)
            IF (iblock == 0) CYCLE
            ibk = (ikind - 1)*n_exponent_ranges + irange
            DO jrange = 1, n_exponent_ranges
               jblock = atom_range_block(jrange, jatom)
               IF (jblock == 0) CYCLE
               IF (iatom == jatom .AND. jrange < irange) CYCLE
               jbk = (jkind - 1)*n_exponent_ranges + jrange
               IF (NORM2(pair_rab(:, ipair_cell)) > range_basis(ibk)%gto_basis_set%kind_radius + &
                   range_basis(jbk)%gto_basis_set%kind_radius) CYCLE
               CALL dbcsr_get_stored_coordinates(block_owners, MIN(iblock, jblock), &
                                                 MAX(iblock, jblock), owner)
               IF (owner /= para_env%mepos) CYCLE
               IF (.NOT. ASSOCIATED(block_list(iblock, jbk)%neighbor_list)) THEN
                  CALL add_neighbor_list(sab_x2c(ibk + nbk*(jbk - 1))%neighbor_list_set, iblock, &
                                         block_list(iblock, jbk)%neighbor_list)
               END IF
               CALL add_neighbor_node(block_list(iblock, jbk)%neighbor_list, jblock, &
                                      pair_atoms_cell(3:5, ipair_cell), pair_rab(:, ipair_cell))
            END DO
         END DO
      END DO
      CALL dbcsr_release(block_owners)
      DEALLOCATE (atom_range_block, pair_atoms_cell, pair_rab, block_list)

   END SUBROUTINE x2c_blocks_and_neighbor_list

! **************************************************************************************************
!> \brief DBCSR matrices of the X2C blocks, set to zero: in every cell R the blocks of the pairs
!>        (a, b, R) of the neighbor list, (min(a, b), max(a, b)), each block once (at the Γ point
!>        several cells R give the same block; DBCSR does not accept a block reserved twice).
!> \param dist distribution of the blocks
!> \param block_size number of functions of every block
!> \param nl symmetric neighbor list of the block pairs
!> \param x2c_kpoints cells R of the images; not associated: Γ point, all R in one image
!> \param nmatrix number of matrices per cell R
!> \param nimg number of cells R
!> \param matrices (nmatrix, nimg)
!> \param matrix_type symmetry of the DBCSR matrices; default: symmetric
! **************************************************************************************************
   SUBROUTINE create_x2c_matrices(dist, block_size, nl, x2c_kpoints, nmatrix, nimg, matrices, &
                                  matrix_type)
      TYPE(dbcsr_distribution_type), INTENT(IN)          :: dist
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: block_size
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: nl
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nmatrix, nimg
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrices
      CHARACTER, INTENT(IN), OPTIONAL                    :: matrix_type

      CHARACTER                                          :: my_matrix_type
      INTEGER                                            :: iblock, imatrix, img, ipair, jblock, &
                                                            nblock, npair, npair_img, nunique
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: pair_key
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_pair, pair_col, pair_img, &
                                                            pair_order, pair_row, pairs_of_img, &
                                                            unique_col, unique_row
      INTEGER, DIMENSION(3)                              :: cell
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      ! the local block pairs, sorted by cell R
      nblock = SIZE(block_size)
      npair = 0
      CALL neighbor_list_iterator_create(nl_iterator, nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         npair = npair + 1
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)
      ALLOCATE (pair_img(npair), pair_row(npair), pair_col(npair), pairs_of_img(nimg), &
                first_pair(nimg + 1))
      pairs_of_img(:) = 0
      npair = 0
      CALL neighbor_list_iterator_create(nl_iterator, nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, cell=cell)
         npair = npair + 1
         pair_img(npair) = 1
         IF (ASSOCIATED(x2c_kpoints)) pair_img(npair) = x2c_kpoints%cell_to_index(cell(1), &
                                                                                  cell(2), cell(3))
         pairs_of_img(pair_img(npair)) = pairs_of_img(pair_img(npair)) + 1
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)
      first_pair(1) = 1
      DO img = 1, nimg
         first_pair(img + 1) = first_pair(img) + pairs_of_img(img)
      END DO
      pairs_of_img(:) = 0
      ipair = 0
      CALL neighbor_list_iterator_create(nl_iterator, nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iblock, jatom=jblock)
         ipair = ipair + 1
         img = pair_img(ipair)
         pair_row(first_pair(img) + pairs_of_img(img)) = MIN(iblock, jblock)
         pair_col(first_pair(img) + pairs_of_img(img)) = MAX(iblock, jblock)
         pairs_of_img(img) = pairs_of_img(img) + 1
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      my_matrix_type = dbcsr_type_symmetric
      IF (PRESENT(matrix_type)) my_matrix_type = matrix_type
      NULLIFY (matrices)
      CALL dbcsr_allocate_matrix_set(matrices, nmatrix, nimg)
      DO img = 1, nimg
         DO imatrix = 1, nmatrix
            ALLOCATE (matrices(imatrix, img)%matrix)
            CALL dbcsr_create(matrices(imatrix, img)%matrix, "X2C", dist, my_matrix_type, &
                              block_size, block_size)
         END DO

         ! the blocks of this cell, each once
         npair_img = pairs_of_img(img)
         ALLOCATE (pair_key(npair_img), pair_order(npair_img), unique_row(npair_img), &
                   unique_col(npair_img))
         DO ipair = 1, npair_img
            pair_key(ipair) = INT(pair_row(first_pair(img) + ipair - 1) - 1, int_8)*nblock + &
                              pair_col(first_pair(img) + ipair - 1)
         END DO
         IF (npair_img > 0) CALL sort(pair_key, npair_img, pair_order)
         nunique = 0
         DO ipair = 1, npair_img
            IF (ipair > 1) THEN
               IF (pair_key(ipair) == pair_key(ipair - 1)) CYCLE
            END IF
            nunique = nunique + 1
            unique_row(nunique) = pair_row(first_pair(img) + pair_order(ipair) - 1)
            unique_col(nunique) = pair_col(first_pair(img) + pair_order(ipair) - 1)
         END DO

         DO imatrix = 1, nmatrix
            CALL dbcsr_reserve_blocks(matrices(imatrix, img)%matrix, unique_row(1:nunique), &
                                      unique_col(1:nunique))
            CALL dbcsr_finalize(matrices(imatrix, img)%matrix)
            CALL dbcsr_set(matrices(imatrix, img)%matrix, 0.0_dp)
         END DO
         DEALLOCATE (pair_key, pair_order, unique_row, unique_col)
      END DO
      DEALLOCATE (pair_img, pair_row, pair_col, pairs_of_img, first_pair)

   END SUBROUTINE create_x2c_matrices

! **************************************************************************************************
!> \brief S_pq(R), T_pq(R), V_pq(R), W_pq(R), D_pq(R) of the primitive Gaussians for the block
!>        pairs of the neighbor list, V of the screened nuclei Σ_A -Z_A erfc(α r_A)/r_A,
!>        W_pq = <∇χ_p|V|∇χ_q>; blocks (min(a, b), max(a, b)) as for the kinetic energy
!>        (build_kinetic_matrix). The block pairs (a, b, R) are divided over all MPI ranks, not
!>        only over the owners of the blocks (a cell with few atoms has few blocks but many cells
!>        R); every block is then sent to the rank that owns it.
!> \param qs_env ...
!> \param sab_x2c neighbor list of the blocks
!> \param range_basis primitive basis of every block kind
!> \param block_atom atom of every block
!> \param block_kind block kind of every block
!> \param x2c_kpoints cells R of the images; not associated: Γ point, all R summed in one image
!> \param nimg number of cells R
!> \param primitive_rs S, T, V, W, D for every cell R
!> \param w_so_rs spin-orbit integrals W^α_pq(R) = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q(R)>, α = x, y, z
!>        (ε_αβγ: Levi-Civita symbol), (α, cell R), antisymmetric matrices; from the same
!>        integrals of V as W; only computed if present
! **************************************************************************************************
   SUBROUTINE primitive_matrices_real_space(qs_env, sab_x2c, range_basis, block_atom, block_kind, &
                                            x2c_kpoints, nimg, primitive_rs, w_so_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_x2c
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: range_basis
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_atom, block_kind
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: w_so_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'primitive_matrices_real_space'

      INTEGER :: alpha, first_pair, handle, iatom, ibk, iblock, icol, ikind, imatrix, img, imy, &
         imy_first, ipair_cell, irow, iset, jblock, jmg, jset, last_pair, maxco, maxl, mepos, &
         nblock, ncoa, ncob, nkind, nmatrix, nmy_pair_cell, nnuclei, npair_cell, nsa, nsb, &
         nsgf_max, nspin_orbit, nthread, owner, pos_int
      INTEGER(KIND=int_8)                                :: numbers_in_round, numbers_of_pair, &
                                                            pos_real
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: my_pos_real, numbers_for_owner, &
                                                            owner_pos_real
      INTEGER, ALLOCATABLE, DIMENSION(:) :: atom_c, count_block, my_owner, my_pos_block, &
         my_pos_int, recv_count_int, recv_count_real, recv_displ_int, recv_displ_real, recv_int, &
         send_count_int, send_count_real, send_displ_int, send_displ_real, send_int
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: pair_blocks_cell
      INTEGER, DIMENSION(:), POINTER                     :: block_size
      LOGICAL                                            :: found, found_minus_r
      REAL(KIND=dp)                                      :: background, c2, transpose_sign
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: charge_c, nucleus_radius, radius_c, &
                                                            recv_real, round_real, send_real, zeff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dar, kab, pab, pair_rab, rac, sab, vab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: pair_block, wab
      REAL(KIND=dp), DIMENSION(3)                        :: rab
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block, block_minus_r
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nucleus_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sac_x2c
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, nkind=nkind, particle_set=particle_set, para_env=para_env)

      CALL dbcsr_get_info(primitive_rs(1, 1)%matrix, nblkrows_total=nblock, &
                          row_blk_size=block_size)

      CALL neighbor_list_pairs_on_all_ranks(sab_x2c, para_env, pair_blocks_cell, pair_rab)
      CALL screened_nuclei_neighbor_list(qs_env, zeff, nucleus_radius, sac_x2c)

      ! largest l, block and number of Cartesian primitive functions of one set
      maxl = 0
      nsgf_max = 0
      maxco = 0
      DO ibk = 1, nkind*n_exponent_ranges
         basis_a => range_basis(ibk)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_a)) CYCLE
         maxl = MAX(maxl, MAXVAL(basis_a%lmax))
         nsgf_max = MAX(nsgf_max, basis_a%nsgf)
         DO iset = 1, basis_a%nset
            maxco = MAX(maxco, basis_a%npgf(iset)*ncoset(basis_a%lmax(iset)))
         END DO
      END DO
      ! Hermite Gaussians of screened_nuclei_integrals: order up to l_a + l_b + 2
      CALL init_orbital_pointers(2*maxl + 2)
      CALL init_md_ftable(2*maxl + 2)
      c2 = c_light_au**2
      ! S, T, V, W, D and, with w_so_rs, W^x, W^y, W^z in the rows n_primitive_matrices + α
      nspin_orbit = 0
      IF (PRESENT(w_so_rs)) nspin_orbit = 3
      nmatrix = n_primitive_matrices + nspin_orbit

      ! the pairs ipair_cell = mepos + 1, mepos + 1 + num_pe, ... of this rank, the rank that owns
      ! every block and the position of every block in the send buffers
      CALL block_pairs_of_this_rank(primitive_rs(1, 1)%matrix, pair_blocks_cell, block_size, &
                                    para_env, nmatrix, nmy_pair_cell, my_owner, my_pos_block, &
                                    my_pos_real, count_block, numbers_for_owner)
      ALLOCATE (send_count_int(0:para_env%num_pe - 1), send_displ_int(0:para_env%num_pe - 1), &
                send_count_real(0:para_env%num_pe - 1), send_displ_real(0:para_env%num_pe - 1), &
                owner_pos_real(0:para_env%num_pe - 1), my_pos_int(nmy_pair_cell))
      send_count_int(:) = 3*count_block(:)
      send_displ_int(0) = 0
      owner_pos_real(0) = 0
      DO owner = 1, para_env%num_pe - 1
         send_displ_int(owner) = send_displ_int(owner - 1) + send_count_int(owner - 1)
         owner_pos_real(owner) = owner_pos_real(owner - 1) + numbers_for_owner(owner - 1)
      END DO
      ALLOCATE (send_int(SUM(send_count_int)), send_real(SUM(numbers_for_owner)))
      DO imy = 1, nmy_pair_cell
         my_pos_int(imy) = 3*my_pos_block(imy) + send_displ_int(my_owner(imy))
         my_pos_real(imy) = my_pos_real(imy) + owner_pos_real(my_owner(imy))
      END DO

      nthread = 1
!$    nthread = omp_get_max_threads()
      CALL neighbor_list_iterator_create(nucleus_iterator, sac_x2c, search=.TRUE., nthread=nthread)

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(nmy_pair_cell, para_env, pair_blocks_cell, pair_rab, particle_set, range_basis, &
!$OMP        block_atom, block_kind, nucleus_iterator, nucleus_radius, zeff, c2, &
!$OMP        maxco, nsgf_max, ncoset, x2c_kpoints, my_pos_int, my_pos_real, send_int, &
!$OMP        send_real, nspin_orbit, nmatrix, nkind) &
!$OMP PRIVATE(imy, ipair_cell, iblock, jblock, iatom, ikind, rab, basis_a, basis_b, iset, jset, &
!$OMP         ncoa, ncob, nnuclei, atom_c, charge_c, radius_c, rac, nsa, nsb, img, irow, icol, &
!$OMP         imatrix, alpha, pos_int, pos_real, mepos, sab, kab, vab, pab, dar, pair_block, wab)
      mepos = 0
!$    mepos = omp_get_thread_num()
      ! Cartesian integrals of one pair of sets, spherical block of the block pair
      ALLOCATE (sab(maxco, maxco), kab(maxco, maxco), vab(maxco, maxco), pab(maxco, maxco), &
                dar(maxco, maxco), pair_block(nsgf_max, nsgf_max, nmatrix))
      ! without w_so_rs, wab stays unallocated and counts as an absent optional argument below
      IF (nspin_orbit > 0) ALLOCATE (wab(maxco, maxco, nspin_orbit))

!$OMP DO SCHEDULE(DYNAMIC)
      DO imy = 1, nmy_pair_cell
         ipair_cell = para_env%mepos + 1 + (imy - 1)*para_env%num_pe
         iblock = pair_blocks_cell(1, ipair_cell)
         jblock = pair_blocks_cell(2, ipair_cell)
         ! atom A of block a: the screened nuclei C around A
         iatom = block_atom(iblock)
         ikind = particle_set(iatom)%atomic_kind%kind_number
         rab(:) = pair_rab(:, ipair_cell)
         basis_a => range_basis(block_kind(iblock))%gto_basis_set
         basis_b => range_basis(block_kind(jblock))%gto_basis_set
         CALL screened_nuclei_of_atom(nucleus_iterator, nkind, ikind, iatom, mepos, zeff, &
                                      nucleus_radius, nnuclei, atom_c, charge_c, radius_c, rac)

         ! S, T, V, W and D of one pair of sets, V, W and D of all screened nuclei C, then to the
         ! spherical primitive functions of the block pair
         nsa = basis_a%nsgf
         nsb = basis_b%nsgf
         DO iset = 1, basis_a%nset
            IF (basis_a%npgf(iset) == 0) CYCLE
            ncoa = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset))
            DO jset = 1, basis_b%nset
               IF (basis_b%npgf(jset) == 0) CYCLE
               ncob = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset))
               sab(1:ncoa, 1:ncob) = 0.0_dp
               kab(1:ncoa, 1:ncob) = 0.0_dp
               CALL overlap_ab(basis_a%lmax(iset), basis_a%lmin(iset), basis_a%npgf(iset), &
                               basis_a%pgf_radius(:, iset), basis_a%zet(:, iset), &
                               basis_b%lmax(jset), basis_b%lmin(jset), basis_b%npgf(jset), &
                               basis_b%pgf_radius(:, jset), basis_b%zet(:, jset), &
                               rab, sab=sab)
               CALL kinetic(basis_a%lmax(iset), basis_a%lmin(iset), basis_a%npgf(iset), &
                            basis_a%pgf_radius(:, iset), basis_a%zet(:, iset), &
                            basis_b%lmax(jset), basis_b%lmin(jset), basis_b%npgf(jset), &
                            basis_b%pgf_radius(:, jset), basis_b%zet(:, jset), &
                            rab, kab=kab)

               CALL screened_nuclei_integrals(basis_a%lmax(iset), basis_a%npgf(iset), &
                                              basis_a%zet(:, iset), basis_a%pgf_radius(:, iset), &
                                              basis_b%lmax(jset), basis_b%npgf(jset), &
                                              basis_b%zet(:, jset), basis_b%pgf_radius(:, jset), &
                                              rab, screening_exponent, nnuclei, charge_c, &
                                              radius_c, rac, vab, pab, dar, wab)
               dar(1:ncoa, 1:ncob) = pi/(2.0_dp*c2)*dar(1:ncoa, 1:ncob)

               CALL contract_to_spherical(basis_a, basis_b, iset, jset, sab, .TRUE., &
                                          pair_block(1:nsa, 1:nsb, 1))
               CALL contract_to_spherical(basis_a, basis_b, iset, jset, kab, .TRUE., &
                                          pair_block(1:nsa, 1:nsb, 2))
               CALL contract_to_spherical(basis_a, basis_b, iset, jset, vab, .FALSE., &
                                          pair_block(1:nsa, 1:nsb, 3))
               CALL contract_to_spherical(basis_a, basis_b, iset, jset, pab, .FALSE., &
                                          pair_block(1:nsa, 1:nsb, 4))
               CALL contract_to_spherical(basis_a, basis_b, iset, jset, dar, .FALSE., &
                                          pair_block(1:nsa, 1:nsb, darwin_row))
               DO alpha = 1, nspin_orbit
                  CALL contract_to_spherical(basis_a, basis_b, iset, jset, wab(:, :, alpha), &
                                             .FALSE., &
                                             pair_block(1:nsa, 1:nsb, n_primitive_matrices + alpha))
               END DO
            END DO
         END DO

         ! block (min(a, b), max(a, b)) of cell R, as in build_kinetic_matrix
         img = 1
         IF (ASSOCIATED(x2c_kpoints)) THEN
            img = x2c_kpoints%cell_to_index(pair_blocks_cell(3, ipair_cell), &
                                            pair_blocks_cell(4, ipair_cell), &
                                            pair_blocks_cell(5, ipair_cell))
         END IF
         irow = MIN(iblock, jblock)
         icol = MAX(iblock, jblock)
         pos_int = my_pos_int(imy)
         send_int(pos_int + 1:pos_int + 3) = [irow, icol, img]
         pos_real = my_pos_real(imy)
         DO imatrix = 1, nmatrix
            IF (iblock <= jblock) THEN
               send_real(pos_real + 1:pos_real + nsa*nsb) = &
                  RESHAPE(pair_block(1:nsa, 1:nsb, imatrix), [nsa*nsb])
            ELSE IF (imatrix <= n_primitive_matrices) THEN
               send_real(pos_real + 1:pos_real + nsa*nsb) = &
                  RESHAPE(TRANSPOSE(pair_block(1:nsa, 1:nsb, imatrix)), [nsa*nsb])
            ELSE
               ! W^α_qp(-R) = -W^α_pq(R): the block (b, a) is minus the transpose of (a, b)
               send_real(pos_real + 1:pos_real + nsa*nsb) = &
                  RESHAPE(-TRANSPOSE(pair_block(1:nsa, 1:nsb, imatrix)), [nsa*nsb])
            END IF
            pos_real = pos_real + nsa*nsb
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (sab, kab, vab, pab, dar, pair_block)
      IF (nspin_orbit > 0) DEALLOCATE (wab)
!$OMP END PARALLEL
      CALL neighbor_list_iterator_release(nucleus_iterator)
      CALL release_neighbor_list_sets(sac_x2c)

      ! every block to the rank that owns it, in rounds of consecutive pairs ipair_cell with at
      ! most numbers_per_round numbers of all ranks together, so that the counts and positions of
      ! the receiving ranks stay default integers (all blocks of a small cell go to a few ranks)
      ALLOCATE (recv_count_int(0:para_env%num_pe - 1), recv_count_real(0:para_env%num_pe - 1), &
                recv_displ_int(0:para_env%num_pe - 1), recv_displ_real(0:para_env%num_pe - 1))
      npair_cell = SIZE(pair_blocks_cell, 2)
      last_pair = 0
      imy_first = 1
      DO WHILE (last_pair < npair_cell)
         first_pair = last_pair + 1
         numbers_in_round = 0
         DO WHILE (last_pair < npair_cell)
            nsa = block_size(pair_blocks_cell(1, last_pair + 1))
            nsb = block_size(pair_blocks_cell(2, last_pair + 1))
            numbers_of_pair = nmatrix*INT(nsa*nsb, int_8)
            IF (last_pair >= first_pair .AND. &
                numbers_in_round + numbers_of_pair > numbers_per_round) EXIT
            numbers_in_round = numbers_in_round + numbers_of_pair
            last_pair = last_pair + 1
         END DO

         ! the pairs of this rank in the round are consecutive in the send buffers of each owner
         send_count_int(:) = 0
         send_count_real(:) = 0
         send_displ_int(:) = 0
         DO imy = imy_first, nmy_pair_cell
            ipair_cell = para_env%mepos + 1 + (imy - 1)*para_env%num_pe
            IF (ipair_cell > last_pair) EXIT
            owner = my_owner(imy)
            IF (send_count_int(owner) == 0) THEN
               send_displ_int(owner) = my_pos_int(imy)
               owner_pos_real(owner) = my_pos_real(imy)
            END IF
            nsa = block_size(pair_blocks_cell(1, ipair_cell))
            nsb = block_size(pair_blocks_cell(2, ipair_cell))
            send_count_int(owner) = send_count_int(owner) + 3
            send_count_real(owner) = send_count_real(owner) + nmatrix*nsa*nsb
            imy_first = imy + 1
         END DO
         CALL para_env%alltoall(send_count_int, recv_count_int, 1)
         CALL para_env%alltoall(send_count_real, recv_count_real, 1)
         recv_displ_int(0) = 0
         recv_displ_real(0) = 0
         send_displ_real(0) = 0
         DO owner = 1, para_env%num_pe - 1
            recv_displ_int(owner) = recv_displ_int(owner - 1) + recv_count_int(owner - 1)
            recv_displ_real(owner) = recv_displ_real(owner - 1) + recv_count_real(owner - 1)
            send_displ_real(owner) = send_displ_real(owner - 1) + send_count_real(owner - 1)
         END DO
         ALLOCATE (recv_int(SUM(recv_count_int)), recv_real(SUM(recv_count_real)), &
                   round_real(SUM(send_count_real)))
         ! the positions in send_real can exceed the default integers of MPI: copy the numbers of
         ! this round to round_real
         DO owner = 0, para_env%num_pe - 1
            round_real(send_displ_real(owner) + 1: &
                       send_displ_real(owner) + send_count_real(owner)) = &
               send_real(owner_pos_real(owner) + 1:owner_pos_real(owner) + send_count_real(owner))
         END DO
         CALL para_env%alltoall(send_int, send_count_int, send_displ_int, &
                                recv_int, recv_count_int, recv_displ_int)
         CALL para_env%alltoall(round_real, send_count_real, send_displ_real, &
                                recv_real, recv_count_real, recv_displ_real)
         DEALLOCATE (round_real)
         pos_real = 0
         DO pos_int = 0, SIZE(recv_int) - 3, 3
            irow = recv_int(pos_int + 1)
            icol = recv_int(pos_int + 2)
            img = recv_int(pos_int + 3)
            nsa = block_size(irow)
            nsb = block_size(icol)
            DO imatrix = 1, nmatrix
               IF (imatrix <= n_primitive_matrices) THEN
                  CALL dbcsr_get_block_p(matrix=primitive_rs(imatrix, img)%matrix, row=irow, &
                                         col=icol, block=block, found=found)
               ELSE
                  alpha = imatrix - n_primitive_matrices
                  CALL dbcsr_get_block_p(matrix=w_so_rs(alpha, img)%matrix, row=irow, col=icol, &
                                         block=block, found=found)
               END IF
               CPASSERT(found)
               block(:, :) = block(:, :) + &
                             RESHAPE(recv_real(pos_real + 1:pos_real + nsa*nsb), [nsa, nsb])
               pos_real = pos_real + nsa*nsb
            END DO
         END DO
         DEALLOCATE (recv_int, recv_real)
      END DO

      ! M_aa(R) and M_aa(-R)^T of one block a are computed apart and with the large coefficients of
      ! the orthonormalised primitive Gaussians, so they differ by rounding (ZnSe: 5e-5 in S_AA(0));
      ! their mean makes S(k), T(k), V(k), W(k) Hermitian, which the decoupling assumes (W^α of
      ! spin-orbit coupling: W^α_AA(-R)^T = -W^α_AA(R))
      DO img = 1, nimg
         jmg = 1
         IF (ASSOCIATED(x2c_kpoints)) THEN
            jmg = x2c_kpoints%cell_to_index(-x2c_kpoints%index_to_cell(1, img), &
                                            -x2c_kpoints%index_to_cell(2, img), &
                                            -x2c_kpoints%index_to_cell(3, img))
         END IF
         IF (jmg < img) CYCLE
         DO iblock = 1, nblock
            DO imatrix = 1, nmatrix
               IF (imatrix <= n_primitive_matrices) THEN
                  transpose_sign = 1.0_dp
                  CALL dbcsr_get_block_p(matrix=primitive_rs(imatrix, img)%matrix, row=iblock, &
                                         col=iblock, block=block, found=found)
                  IF (found) CALL dbcsr_get_block_p(matrix=primitive_rs(imatrix, jmg)%matrix, &
                                                    row=iblock, col=iblock, block=block_minus_r, &
                                                    found=found_minus_r)
               ELSE
                  alpha = imatrix - n_primitive_matrices
                  transpose_sign = -1.0_dp
                  CALL dbcsr_get_block_p(matrix=w_so_rs(alpha, img)%matrix, row=iblock, &
                                         col=iblock, block=block, found=found)
                  IF (found) CALL dbcsr_get_block_p(matrix=w_so_rs(alpha, jmg)%matrix, &
                                                    row=iblock, col=iblock, block=block_minus_r, &
                                                    found=found_minus_r)
               END IF
               IF (.NOT. found) CYCLE
               CPASSERT(found_minus_r)
               IF (jmg == img) THEN
                  block(:, :) = 0.5_dp*(block + transpose_sign*TRANSPOSE(block))
               ELSE
                  block(:, :) = 0.5_dp*(block + transpose_sign*TRANSPOSE(block_minus_r))
                  block_minus_r(:, :) = transpose_sign*TRANSPOSE(block)
               END IF
            END DO
         END DO
      END DO

      ! 3d-periodic cell: D_pq(R) -> D_pq(R) - π/(2c^2) Σ_A Z_A/Ω S_pq(R)
      !
      background = darwin_background_factor(qs_env, zeff)
      DO img = 1, nimg
         CALL dbcsr_add(primitive_rs(darwin_row, img)%matrix, primitive_rs(1, img)%matrix, &
                        1.0_dp, -background)
      END DO

      CALL timestop(handle)

   END SUBROUTINE primitive_matrices_real_space

! **************************************************************************************************
!> \brief The block pairs (a, b, R) ipair_cell = mepos + 1, mepos + 1 + num_pe, ... that this
!>        MPI rank computes, the rank that owns the block (min(a, b), max(a, b)) of each pair and
!>        the position of each block among the blocks for (or from) that owner.
!> \param template matrix with the distribution of the blocks
!> \param pair_blocks_cell (a, b, R_1, R_2, R_3) of all pairs
!> \param block_size number of primitive Gaussians of every block
!> \param para_env ...
!> \param nmatrix number of matrices sent per block
!> \param nmy_pair_cell number of pairs of this rank
!> \param my_owner owner of each pair of this rank
!> \param my_pos_block number of earlier blocks for the same owner
!> \param my_pos_real number of earlier numbers for the same owner
!> \param count_block number of blocks for each owner
!> \param count_real number of numbers for each owner, nmatrix n_a n_b per block
! **************************************************************************************************
   SUBROUTINE block_pairs_of_this_rank(template, pair_blocks_cell, block_size, para_env, &
                                       nmatrix, nmy_pair_cell, my_owner, my_pos_block, &
                                       my_pos_real, count_block, count_real)
      TYPE(dbcsr_type), INTENT(IN)                       :: template
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: pair_blocks_cell
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_size
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: nmatrix
      INTEGER, INTENT(OUT)                               :: nmy_pair_cell
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: my_owner, my_pos_block
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: my_pos_real
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: count_block
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: count_real

      INTEGER                                            :: iblock, imy, ipair_cell, jblock, &
                                                            npair_cell

      npair_cell = SIZE(pair_blocks_cell, 2)
      nmy_pair_cell = 0
      IF (npair_cell > para_env%mepos) THEN
         nmy_pair_cell = (npair_cell - para_env%mepos - 1)/para_env%num_pe + 1
      END IF
      ALLOCATE (count_block(0:para_env%num_pe - 1), count_real(0:para_env%num_pe - 1), &
                my_owner(nmy_pair_cell), my_pos_block(nmy_pair_cell), my_pos_real(nmy_pair_cell))
      count_block(:) = 0
      count_real(:) = 0
      DO imy = 1, nmy_pair_cell
         ipair_cell = para_env%mepos + 1 + (imy - 1)*para_env%num_pe
         iblock = pair_blocks_cell(1, ipair_cell)
         jblock = pair_blocks_cell(2, ipair_cell)
         CALL dbcsr_get_stored_coordinates(template, MIN(iblock, jblock), MAX(iblock, jblock), &
                                           my_owner(imy))
         my_pos_block(imy) = count_block(my_owner(imy))
         my_pos_real(imy) = count_real(my_owner(imy))
         count_block(my_owner(imy)) = count_block(my_owner(imy)) + 1
         count_real(my_owner(imy)) = count_real(my_owner(imy)) + &
                                     nmatrix*block_size(iblock)*block_size(jblock)
      END DO

   END SUBROUTINE block_pairs_of_this_rank

! **************************************************************************************************
!> \brief All pairs (i, j) and cells R of a neighbor list (of atoms or of blocks), collected from
!>        all MPI ranks.
!> \param nl neighbor list, distributed over the ranks
!> \param para_env ...
!> \param pair_cell (i, j, R_1, R_2, R_3) of every pair
!> \param pair_rab vector from the atom of i to the atom of j + R of every pair
! **************************************************************************************************
   SUBROUTINE neighbor_list_pairs_on_all_ranks(nl, para_env, pair_cell, pair_rab)
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: nl
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, ALLOCATABLE, DIMENSION(:, :), INTENT(OUT) :: pair_cell
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: pair_rab

      INTEGER                                            :: i, irank, j, nlocal, npair_cell
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: all_int, local_int, rank_count, &
                                                            rank_displ
      INTEGER, DIMENSION(3)                              :: cell
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: all_real, local_real
      REAL(KIND=dp), DIMENSION(3)                        :: rab
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      nlocal = 0
      CALL neighbor_list_iterator_create(nl_iterator, nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         nlocal = nlocal + 1
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      ALLOCATE (local_int(5*nlocal), local_real(3*nlocal))
      nlocal = 0
      CALL neighbor_list_iterator_create(nl_iterator, nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=i, jatom=j, r=rab, cell=cell)
         local_int(5*nlocal + 1:5*nlocal + 5) = [i, j, cell(1), cell(2), cell(3)]
         local_real(3*nlocal + 1:3*nlocal + 3) = rab(:)
         nlocal = nlocal + 1
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      ALLOCATE (rank_count(0:para_env%num_pe - 1), rank_displ(0:para_env%num_pe - 1))
      rank_count(:) = 0
      rank_count(para_env%mepos) = nlocal
      CALL para_env%sum(rank_count)
      npair_cell = SUM(rank_count)
      rank_displ(0) = 0
      DO irank = 1, para_env%num_pe - 1
         rank_displ(irank) = rank_displ(irank - 1) + rank_count(irank - 1)
      END DO
      ALLOCATE (all_int(5*npair_cell), all_real(3*npair_cell))
      CALL para_env%allgatherv(local_int, all_int, 5*rank_count, 5*rank_displ)
      CALL para_env%allgatherv(local_real, all_real, 3*rank_count, 3*rank_displ)

      ALLOCATE (pair_cell(5, npair_cell), pair_rab(3, npair_cell))
      pair_cell(:, :) = RESHAPE(all_int, [5, npair_cell])
      pair_rab(:, :) = RESHAPE(all_real, [3, npair_cell])

   END SUBROUTINE neighbor_list_pairs_on_all_ranks

! **************************************************************************************************
!> \brief Radius beyond which Z erfc(α r)/r of a screened nucleus is below EPS_CORE_CHARGE.
!> \param zeff nuclear charge Z
!> \param eps_core_charge ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION screened_nucleus_radius(zeff, eps_core_charge) RESULT(radius)
      REAL(KIND=dp), INTENT(IN)                          :: zeff, eps_core_charge
      REAL(KIND=dp)                                      :: radius

      radius = 1.0_dp
      DO WHILE (zeff*ERFC(SQRT(screening_exponent)*radius)/radius > eps_core_charge)
         radius = radius + 0.5_dp
      END DO

   END FUNCTION screened_nucleus_radius

! **************************************************************************************************
!> \brief Neighbor list of the orbital basis and the screened nuclei -Z_C erfc(α r)/r, with all
!>        atoms A on every MPI rank.
!> \param qs_env ...
!> \param zeff nuclear charge Z of every kind
!> \param nucleus_radius radius of the screened nucleus of every kind
!> \param sac_x2c neighbor list (A, C)
! **************************************************************************************************
   SUBROUTINE screened_nuclei_neighbor_list(qs_env, zeff, nucleus_radius, sac_x2c)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: zeff, nucleus_radius
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sac_x2c

      INTEGER                                            :: iatom, ikind, nkind
      REAL(KIND=dp)                                      :: subcells
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: orb_radius
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: pair_radius
      TYPE(all_potential_type), POINTER                  :: all_potential
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell_ptr
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      TYPE(local_atoms_type), ALLOCATABLE, DIMENSION(:)  :: atom2d
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, nkind=nkind, qs_kind_set=qs_kind_set, particle_set=particle_set, &
                      atomic_kind_set=atomic_kind_set, cell=cell_ptr, dft_control=dft_control)

      ALLOCATE (orb_radius(nkind), nucleus_radius(nkind), zeff(nkind), pair_radius(nkind, nkind))
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type="ORB", &
                          all_potential=all_potential)
         CALL get_potential(potential=all_potential, zeff=zeff(ikind))
         orb_radius(ikind) = orb_basis%kind_radius
         nucleus_radius(ikind) = screened_nucleus_radius(zeff(ikind), &
                                                         dft_control%qs_control%eps_core_charge)
      END DO
      CALL pair_radius_setup([(.TRUE., ikind=1, nkind)], [(.TRUE., ikind=1, nkind)], &
                             orb_radius, nucleus_radius, pair_radius)
      CALL section_vals_val_get(qs_env%input, "DFT%SUBCELLS", r_val=subcells)
      ALLOCATE (atom2d(nkind))
      DO ikind = 1, nkind
         CALL get_atomic_kind(atomic_kind_set(ikind), atom_list=atom2d(ikind)%list)
         ALLOCATE (atom2d(ikind)%list_local_a_index(SIZE(atom2d(ikind)%list)))
         atom2d(ikind)%list_local_a_index(:) = [(iatom, iatom=1, SIZE(atom2d(ikind)%list))]
      END DO
      NULLIFY (sac_x2c)
      CALL build_neighbor_lists(sac_x2c, particle_set, atom2d, cell_ptr, pair_radius, &
                                subcells=subcells, operator_type="ABC", nlname="sac_x2c")
      CALL atom2d_cleanup(atom2d)

   END SUBROUTINE screened_nuclei_neighbor_list

! **************************************************************************************************
!> \brief The screened nuclei C around one atom A.
!> \param nucleus_iterator iterator of the neighbor list of screened_nuclei_neighbor_list
!> \param nkind number of kinds
!> \param ikind kind of A
!> \param iatom atom A
!> \param mepos OpenMP thread
!> \param zeff nuclear charge of every kind
!> \param nucleus_radius radius of every kind
!> \param nnuclei number of nuclei C
!> \param atom_c atom C
!> \param charge_c Z_C
!> \param radius_c radius of the nucleus C
!> \param rac R_C - R_A
! **************************************************************************************************
   SUBROUTINE screened_nuclei_of_atom(nucleus_iterator, nkind, ikind, iatom, mepos, zeff, &
                                      nucleus_radius, nnuclei, atom_c, charge_c, radius_c, rac)
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nucleus_iterator
      INTEGER, INTENT(IN)                                :: nkind, ikind, iatom, mepos
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zeff, nucleus_radius
      INTEGER, INTENT(OUT)                               :: nnuclei
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: atom_c
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: charge_c, radius_c
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: rac

      INTEGER                                            :: inucleus, kkind, nnode

      nnuclei = 0
      DO kkind = 1, nkind
         CALL nl_set_sub_iterator(nucleus_iterator, ikind, kkind, iatom, mepos=mepos)
         CALL get_iterator_info(nucleus_iterator, mepos=mepos, nnode=nnode)
         nnuclei = nnuclei + nnode
      END DO
      ALLOCATE (atom_c(nnuclei), charge_c(nnuclei), radius_c(nnuclei), rac(3, nnuclei))
      inucleus = 0
      DO kkind = 1, nkind
         CALL nl_set_sub_iterator(nucleus_iterator, ikind, kkind, iatom, mepos=mepos)
         DO WHILE (nl_sub_iterate(nucleus_iterator, mepos=mepos) == 0)
            inucleus = inucleus + 1
            CALL get_iterator_info(nucleus_iterator, mepos=mepos, jatom=atom_c(inucleus), &
                                   r=rac(:, inucleus))
            charge_c(inucleus) = zeff(kkind)
            radius_c(inucleus) = nucleus_radius(kkind)
         END DO
      END DO

   END SUBROUTINE screened_nuclei_of_atom

! **************************************************************************************************
!> \brief 3d-periodic cell: the electrostatics of CP2K neutralises the nuclear charges with a
!>        uniform background, so the mean smooth nuclear charge Σ_A Z_A/Ω gives no Darwin term,
!>        D_pq(R) -> D_pq(R) - κ S_pq(R). Returns κ = π/(2c^2) Σ_A Z_A/Ω (0 without 3d periodicity).
!> \param qs_env ...
!> \param zeff nuclear charge Z of every kind
!> \return ...
! **************************************************************************************************
   FUNCTION darwin_background_factor(qs_env, zeff) RESULT(background)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zeff
      REAL(KIND=dp)                                      :: background

      INTEGER                                            :: iatom, natom
      TYPE(cell_type), POINTER                           :: cell_ptr
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL get_qs_env(qs_env, natom=natom, particle_set=particle_set, cell=cell_ptr)
      background = 0.0_dp
      IF (ALL(cell_ptr%perd == 1)) THEN
         DO iatom = 1, natom
            background = background + zeff(particle_set(iatom)%atomic_kind%kind_number)
         END DO
         background = pi/(2.0_dp*c_light_au**2)*background/cell_ptr%deth
      END IF

   END FUNCTION darwin_background_factor

! **************************************************************************************************
!> \brief Cartesian integrals of one pair of sets (iset of atom A, jset of atom B) to the spherical
!>        primitive functions of the two sets in the block of the atom pair.
!> \param basis_a ...
!> \param basis_b ...
!> \param iset set of atom A
!> \param jset set of atom B
!> \param cartesian integrals of the pair of sets
!> \param compact Cartesian functions only from lmin to lmax of every set (overlap_ab, kinetic);
!>        otherwise all Cartesian functions up to lmax (screened_nuclei_integrals)
!> \param spherical block of the atom pair, nsgf(a) x nsgf(b); the rows of iset and columns of
!>        jset are set
! **************************************************************************************************
   SUBROUTINE contract_to_spherical(basis_a, basis_b, iset, jset, cartesian, compact, spherical)
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      INTEGER, INTENT(IN)                                :: iset, jset
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: cartesian
      LOGICAL, INTENT(IN)                                :: compact
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: spherical

      INTEGER                                            :: ncoa, ncob, nsa, nsb, sgfa, sgfb
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: coef_a, coef_b

      IF (compact) THEN
         coef_a => basis_a%scon
         coef_b => basis_b%scon
      ELSE
         coef_a => basis_a%sphi
         coef_b => basis_b%sphi
      END IF
      ncoa = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset))
      IF (compact) ncoa = ncoa - basis_a%npgf(iset)*ncoset(basis_a%lmin(iset) - 1)
      sgfa = basis_a%first_sgf(1, iset)
      nsa = basis_a%nsgf_set(iset)
      ncob = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset))
      IF (compact) ncob = ncob - basis_b%npgf(jset)*ncoset(basis_b%lmin(jset) - 1)
      sgfb = basis_b%first_sgf(1, jset)
      nsb = basis_b%nsgf_set(jset)
      CALL ab_contract(spherical(sgfa:sgfa + nsa - 1, sgfb:sgfb + nsb - 1), cartesian, &
                       coef_a(:, sgfa:sgfa + nsa - 1), coef_b(:, sgfb:sgfb + nsb - 1), ncoa, ncob, &
                       nsa, nsb)

   END SUBROUTINE contract_to_spherical

! **************************************************************************************************
!> \brief Contraction coefficients as a full matrix, C_pμ of the unit cell, block diagonal in the
!>        atoms.
!> \param matrix_primitive matrix with the blocks of the primitive Gaussians
!> \param matrix_ao matrix with the blocks of the atomic orbitals
!> \param block_atom atom of every block of the primitive Gaussians
!> \param block_kind block kind of every block of the primitive Gaussians
!> \param contraction C_pμ of every block kind
!> \param struct_primitive distribution of the full matrices of the primitive Gaussians
!> \param contraction_matrix C_pμ, created here
! **************************************************************************************************
   SUBROUTINE contraction_coefficients_full_matrix(matrix_primitive, matrix_ao, block_atom, &
                                                   block_kind, contraction, struct_primitive, &
                                                   contraction_matrix)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_primitive, matrix_ao
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_atom, block_kind
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: contraction
      TYPE(cp_fm_struct_type), POINTER                   :: struct_primitive
      TYPE(cp_cfm_type), INTENT(OUT)                     :: contraction_matrix

      INTEGER                                            :: iatom, iblock, nao, nblock
      INTEGER, DIMENSION(:), POINTER                     :: ao_offset, ao_size, prim_offset, &
                                                            prim_size

      CALL dbcsr_get_info(matrix_primitive, nblkrows_total=nblock, row_blk_size=prim_size, &
                          row_blk_offset=prim_offset)
      CALL dbcsr_get_info(matrix_ao, nfullrows_total=nao, row_blk_size=ao_size, &
                          row_blk_offset=ao_offset)
      CALL cp_cfm_create(contraction_matrix, struct_primitive, ncol=nao, set_zero=.TRUE.)
      DO iblock = 1, nblock
         iatom = block_atom(iblock)
         CALL cp_cfm_set_submatrix(contraction_matrix, &
                                   CMPLX(contraction(1:prim_size(iblock), 1:ao_size(iatom), &
                                                     block_kind(iblock)), KIND=dp), &
                                   prim_offset(iblock), ao_offset(iatom))
      END DO

   END SUBROUTINE contraction_coefficients_full_matrix

! **************************************************************************************************
!> \brief Γ point: Δh_μν = Σ_pq C_pμ [h^X2C - T - V]_pq C_qν of the matrices summed over all cells
!>        R, full matrices distributed over all MPI ranks; forces: Ḡ^M_pq of M = S, T, V, W;
!>        spin-orbit matrices: L̃^α_μν = -Σ_pq C_pμ [B^† W^α B]_pq C_qν/(4c^2).
!> \param qs_env ...
!> \param primitive_rs S, T, V, W of the primitive Gaussians (one image)
!> \param block_atom atom of every block of the primitive Gaussians
!> \param block_kind block kind of every block of the primitive Gaussians
!> \param contraction C_pμ of every block kind
!> \param correction_rs Δh_μν (one image)
!> \param matrix_p density matrix P_μν (spin, one image), spin 1 summed over the spins, for forces
!> \param adjoint_rs Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W (one image), created here, for forces
!> \param w_so_rs W^α_pq = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q> (α, one image), antisymmetric
!> \param spin_orbit_rs L̃^α_μν (α, one image), only the blocks of atoms A ≤ B; not with forces
! **************************************************************************************************
   SUBROUTINE x2c_correction_gamma(qs_env, primitive_rs, block_atom, block_kind, contraction, &
                                   correction_rs, matrix_p, adjoint_rs, w_so_rs, spin_orbit_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_atom, block_kind
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: contraction
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: correction_rs
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_p, adjoint_rs, w_so_rs, &
                                                            spin_orbit_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_gamma'

      INTEGER                                            :: alpha, handle, imatrix, nao, nprim
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type)                                  :: contraction_matrix, correction_k, &
                                                            density_k
      TYPE(cp_cfm_type), DIMENSION(3)                    :: spin_orbit_k, w_so_k
      TYPE(cp_cfm_type), DIMENSION(n_dirac_matrices)     :: adjoint_k, operator_k
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao, struct_primitive
      TYPE(cp_fm_type)                                   :: fm_ao, fm_primitive
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CPASSERT(.NOT. (PRESENT(adjoint_rs) .AND. PRESENT(spin_orbit_rs)))
      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)
      CALL dbcsr_get_info(primitive_rs(1, 1)%matrix, nfullrows_total=nprim)
      CALL dbcsr_get_info(correction_rs(1, 1)%matrix, nfullrows_total=nao)
      NULLIFY (struct_ao, struct_primitive)
      CALL cp_fm_struct_create(struct_primitive, para_env=para_env, context=blacs_env, &
                               nrow_global=nprim, ncol_global=nprim)
      CALL cp_fm_struct_create(struct_ao, template_fmstruct=struct_primitive, nrow_global=nao, &
                               ncol_global=nao)
      CALL cp_fm_create(fm_ao, struct_ao)
      CALL cp_cfm_create(correction_k, struct_ao)
      CALL contraction_coefficients_full_matrix(primitive_rs(1, 1)%matrix, &
                                                correction_rs(1, 1)%matrix, block_atom, &
                                                block_kind, contraction, struct_primitive, &
                                                contraction_matrix)

      ! S, T, V, W
      DO imatrix = 1, n_dirac_matrices
         CALL cp_cfm_create(operator_k(imatrix), struct_primitive)
         CALL copy_dbcsr_to_cfm(matrix_re=primitive_rs(imatrix, 1)%matrix, cfm=operator_k(imatrix))
      END DO

      IF (PRESENT(adjoint_rs)) THEN
         ! P_μν
         CALL cp_cfm_create(density_k, struct_ao)
         CALL copy_dbcsr_to_cfm(matrix_re=matrix_p(1, 1)%matrix, cfm=density_k)
         DO imatrix = 1, n_dirac_matrices
            CALL cp_cfm_create(adjoint_k(imatrix), struct_primitive)
         END DO
         CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                  contraction_matrix, correction_k, density_k, adjoint_k)
         CALL cp_fm_create(fm_primitive, struct_primitive)
         DO imatrix = 1, n_dirac_matrices
            CALL cp_cfm_to_fm(adjoint_k(imatrix), mtargetr=fm_primitive)
            ALLOCATE (adjoint_rs(imatrix, 1)%matrix)
            CALL dbcsr_copy(adjoint_rs(imatrix, 1)%matrix, primitive_rs(1, 1)%matrix)
            CALL copy_fm_to_dbcsr(fm_primitive, adjoint_rs(imatrix, 1)%matrix, keep_sparsity=.TRUE.)
            CALL cp_cfm_release(adjoint_k(imatrix))
         END DO
         CALL cp_fm_release(fm_primitive)
         CALL cp_cfm_release(density_k)
      ELSE IF (PRESENT(spin_orbit_rs)) THEN
         DO alpha = 1, 3
            CALL cp_cfm_create(w_so_k(alpha), struct_primitive)
            CALL cp_cfm_create(spin_orbit_k(alpha), struct_ao)
            CALL copy_dbcsr_to_cfm(matrix_re=w_so_rs(alpha, 1)%matrix, cfm=w_so_k(alpha))
         END DO
         CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                  contraction_matrix, correction_k, w_so=w_so_k, &
                                  spin_orbit=spin_orbit_k)
         ! L̃^α is real at the Γ point
         DO alpha = 1, 3
            CALL cp_cfm_to_fm(spin_orbit_k(alpha), mtargetr=fm_ao)
            CALL copy_fm_to_dbcsr(fm_ao, spin_orbit_rs(alpha, 1)%matrix, keep_sparsity=.TRUE.)
            CALL cp_cfm_release(w_so_k(alpha))
            CALL cp_cfm_release(spin_orbit_k(alpha))
         END DO
      ELSE
         CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                  contraction_matrix, correction_k)
      END IF

      CALL cp_cfm_to_fm(correction_k, mtargetr=fm_ao)
      CALL copy_fm_to_dbcsr(fm_ao, correction_rs(1, 1)%matrix, keep_sparsity=.TRUE.)

      DO imatrix = 1, n_dirac_matrices
         CALL cp_cfm_release(operator_k(imatrix))
      END DO
      CALL cp_cfm_release(contraction_matrix)
      CALL cp_cfm_release(correction_k)
      CALL cp_fm_release(fm_ao)
      CALL cp_fm_struct_release(struct_ao)
      CALL cp_fm_struct_release(struct_primitive)

      CALL timestop(handle)

   END SUBROUTINE x2c_correction_gamma

! **************************************************************************************************
!> \brief K-points: Δh_μν(k) = Σ_pq C_pμ [h^X2C(k) - T(k) - V(k)]_pq C_qν at every k-point of the
!>        X2C mesh in its k-point group, then
!>
!>          Δh_μν(R) = g_AB(R) Σ_k w_k e^(-ik·R) Δh_μν(k),
!>
!>        with g_AB(R) = 1/m for the m cells R of the neighbor list with the shortest distance of
!>        the atoms A and B among all cells R + N·L (N: k-point mesh), 0 for the others. The
!>        neighbor list has to contain a cell of every class R + N·L; then
!>        Σ_R e^(ik·R) Δh_μν(R) = Δh_μν(k) at the k-points of the mesh. Spin-orbit matrices: the
!>        same for L̃^α_μν(k) = -Σ_pq C_pμ [B^†(k) W^α(k) B(k)]_pq C_qν/(4c^2). Forces:
!>        Ḡ^M_pq(R) = Σ_k w_k e^(-ik·R) Ḡ^M_pq(k) of M = S, T, V, W in all cells R, with
!>        P_μν(k) = Σ_R e^(ik·R) g_AB(R) P_μν(R).
!> \param qs_env ...
!> \param x2c_kpoints ...
!> \param sab_nl neighbor list of the atomic orbitals
!> \param sab_x2c neighbor list of the blocks of the primitive Gaussians
!> \param primitive_rs S, T, V, W of the primitive Gaussians for every cell R; cleared once their
!>        Bloch sums are prepared (S only without forces)
!> \param block_atom atom of every block of the primitive Gaussians
!> \param block_kind block kind of every block of the primitive Gaussians
!> \param contraction C_pμ of every block kind
!> \param correction_rs Δh_μν(R)
!> \param matrix_p density matrix P_μν(R) (spin, cell R of the SCF), spin 1 summed over the spins,
!>        for forces
!> \param adjoint_rs Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W for every cell R, created here, for forces
!> \param w_so_rs W^α_pq(R) = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q(R)> (α, cell R), antisymmetric; cleared
!>        once their Bloch sums are prepared
!> \param spin_orbit_rs L̃^α_μν(R) (α, cell R), only the blocks of atoms A ≤ B; not with forces
! **************************************************************************************************
   SUBROUTINE x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, sab_x2c, primitive_rs, &
                                     block_atom, block_kind, contraction, correction_rs, &
                                     matrix_p, adjoint_rs, w_so_rs, spin_orbit_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl, sab_x2c
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_atom, block_kind
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: contraction
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: correction_rs
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_p, adjoint_rs, w_so_rs, &
                                                            spin_orbit_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_kpoints'

      INTEGER                                            :: alpha, handle, ik, ikp, imatrix, img, &
                                                            img_scf, kplocal, max_kplocal, nao, &
                                                            nkp_in_memory, nprim, unit_nr
      INTEGER, DIMENSION(3)                              :: cell
      REAL(KIND=dp)                                      :: t1
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: image_weights
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type)                                  :: contraction_matrix, correction_one_k, &
                                                            density_k
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: adjoint_k, correction_k, spin_orbit_k
      TYPE(cp_cfm_type), DIMENSION(3)                    :: spin_orbit_one_k, w_so_k
      TYPE(cp_cfm_type), DIMENSION(n_dirac_matrices)     :: adjoint_one_k, operator_k
      TYPE(cp_fm_struct_type), POINTER                   :: struct_all, struct_ao, &
                                                            struct_ao_columns, struct_primitive, &
                                                            struct_primitive_columns
      TYPE(cp_fm_type), DIMENSION(2)                     :: fmwork
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_rs
      TYPE(dbcsr_type), POINTER                          :: tempmat
      TYPE(kpoint_type), POINTER                         :: scf_kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(rskp_prepared_transform_type)                 :: transform, transform_density, &
                                                            transform_so

      CALL timeset(routineN, handle)

      CPASSERT(.NOT. (PRESENT(adjoint_rs) .AND. PRESENT(spin_orbit_rs)))
      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, kpoints=scf_kpoints)
      unit_nr = cp_logger_get_default_io_unit()
      kplocal = x2c_kpoints%kp_range(2) - x2c_kpoints%kp_range(1) + 1
      max_kplocal = MAXVAL(x2c_kpoints%kp_dist(2, :) - x2c_kpoints%kp_dist(1, :)) + 1
      nkp_in_memory = MAX(min_kp_in_memory, (max_kplocal - 1)/max_fft_runs + 1)
      CALL dbcsr_get_info(primitive_rs(1, 1)%matrix, nfullrows_total=nprim)
      CALL dbcsr_get_info(correction_rs(1, 1)%matrix, nfullrows_total=nao)
      NULLIFY (struct_ao, struct_primitive)
      ! kpoint_density_transform is fast for matrices with whole columns on every MPI rank
      CALL struct_with_whole_columns(struct_ao_columns, x2c_kpoints%para_env_kp, nao)
      CALL cp_fm_struct_create(struct_primitive, para_env=x2c_kpoints%para_env_kp, &
                               context=x2c_kpoints%blacs_env, nrow_global=nprim, &
                               ncol_global=nprim)
      CALL cp_fm_struct_create(struct_ao, template_fmstruct=struct_primitive, nrow_global=nao, &
                               ncol_global=nao)
      CALL contraction_coefficients_full_matrix(primitive_rs(1, 1)%matrix, &
                                                correction_rs(1, 1)%matrix, block_atom, &
                                                block_kind, contraction, struct_primitive, &
                                                contraction_matrix)

      ! S_pq(k), T_pq(k), V_pq(k), W_pq(k) = Σ_R e^(ik·R) X_pq(R) in the k-point groups. GEMM keeps
      ! X_pq(R) of all cells R in every group. FFT (always used for k-points other than those of the
      ! SCF) cuts X_pq(R) into one part per group and computes X_pq(k) of nkp_in_memory k-points of
      ! every group, uses them and replaces them by those of the next k-points
      CALL rskp_transform_prepare(transform, primitive_rs, [1, 2, 3, 4], sab_x2c, &
                                  x2c_kpoints%cell_to_index, struct_primitive, para_env, &
                                  x2c_kpoints%para_env_kp, x2c_kpoints%para_env_inter_kp, &
                                  x2c_kpoints%rskp_transform, &
                                  x2c_kpoints%xkp, kpoint_grid_shape(x2c_kpoints), &
                                  x2c_kpoints%kp_dist, nkp_in_memory=nkp_in_memory)
      DO imatrix = 1, n_dirac_matrices
         CALL cp_cfm_create(operator_k(imatrix), struct_primitive)
      END DO
      CALL cp_cfm_create(correction_one_k, struct_ao)
      ALLOCATE (correction_k(kplocal, 1))

      IF (PRESENT(adjoint_rs)) THEN
         ! P_μν(k) = Σ_R e^(ik·R) g_AB(R) P_μν(R)
         NULLIFY (density_rs)
         CALL dbcsr_allocate_matrix_set(density_rs, 1, SIZE(primitive_rs, 2))
         DO img = 1, SIZE(primitive_rs, 2)
            cell(:) = x2c_kpoints%index_to_cell(:, img)
            img_scf = scf_kpoints%cell_to_index(cell(1), cell(2), cell(3))
            ALLOCATE (density_rs(1, img)%matrix)
            CALL dbcsr_copy(density_rs(1, img)%matrix, matrix_p(1, img_scf)%matrix)
         END DO
         CALL bvk_wigner_seitz_weights_scale_images(density_rs, sab_nl, x2c_kpoints)
         CALL rskp_transform_prepare(transform_density, density_rs, [1], sab_nl, &
                                     x2c_kpoints%cell_to_index, struct_ao, para_env, &
                                     x2c_kpoints%para_env_kp, x2c_kpoints%para_env_inter_kp, &
                                     x2c_kpoints%rskp_transform, &
                                     x2c_kpoints%xkp, kpoint_grid_shape(x2c_kpoints), &
                                     x2c_kpoints%kp_dist, nkp_in_memory=nkp_in_memory)
         CALL dbcsr_deallocate_matrix_set(density_rs)
         CALL cp_cfm_create(density_k, struct_ao)
         CALL struct_with_whole_columns(struct_primitive_columns, x2c_kpoints%para_env_kp, nprim)
         DO imatrix = 1, n_dirac_matrices
            CALL cp_cfm_create(adjoint_one_k(imatrix), struct_primitive)
         END DO
         ALLOCATE (adjoint_k(kplocal, n_dirac_matrices))
      END IF
      ! S_pq(R) is needed again for the Darwin term of the forces
      DO img = 1, SIZE(primitive_rs, 2)
         IF (.NOT. PRESENT(adjoint_rs)) CALL dbcsr_clear(primitive_rs(1, img)%matrix)
         DO imatrix = 2, 4
            CALL dbcsr_clear(primitive_rs(imatrix, img)%matrix)
         END DO
      END DO

      ! W^α_pq(k) from the stored blocks and minus their transposes
      IF (PRESENT(spin_orbit_rs)) THEN
         CALL rskp_transform_prepare(transform_so, w_so_rs, [1, 2, 3], sab_x2c, &
                                     x2c_kpoints%cell_to_index, struct_primitive, para_env, &
                                     x2c_kpoints%para_env_kp, x2c_kpoints%para_env_inter_kp, &
                                     x2c_kpoints%rskp_transform, &
                                     x2c_kpoints%xkp, kpoint_grid_shape(x2c_kpoints), &
                                     x2c_kpoints%kp_dist, mirror_sign=-1, &
                                     nkp_in_memory=nkp_in_memory)
         ALLOCATE (spin_orbit_k(kplocal, 3))
         DO alpha = 1, 3
            CALL cp_cfm_create(w_so_k(alpha), struct_primitive)
            CALL cp_cfm_create(spin_orbit_one_k(alpha), struct_ao)
            DO img = 1, SIZE(w_so_rs, 2)
               CALL dbcsr_clear(w_so_rs(alpha, img)%matrix)
            END DO
         END DO
      END IF

      DO ikp = 1, max_kplocal
         t1 = m_walltime()
         IF (ikp > 1 .AND. MOD(ikp - 1, nkp_in_memory) == 0) THEN
            CALL rskp_transform_next_kpoints(transform, x2c_kpoints%xkp, &
                                             kpoint_grid_shape(x2c_kpoints))
            IF (PRESENT(adjoint_rs)) THEN
               CALL rskp_transform_next_kpoints(transform_density, x2c_kpoints%xkp, &
                                                kpoint_grid_shape(x2c_kpoints))
            END IF
            IF (PRESENT(spin_orbit_rs)) THEN
               CALL rskp_transform_next_kpoints(transform_so, x2c_kpoints%xkp, &
                                                kpoint_grid_shape(x2c_kpoints))
            END IF
         END IF
         IF (ikp > kplocal) CYCLE
         ik = x2c_kpoints%kp_range(1) + ikp - 1
         DO imatrix = 1, n_dirac_matrices
            CALL rskp_transform_evaluate(transform, imatrix, ik, x2c_kpoints%xkp, &
                                         cfm=operator_k(imatrix))
         END DO
         IF (PRESENT(adjoint_rs)) THEN
            CALL rskp_transform_evaluate(transform_density, 1, ik, x2c_kpoints%xkp, cfm=density_k)
            CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                     contraction_matrix, correction_one_k, density_k, &
                                     adjoint_one_k)
            DO imatrix = 1, n_dirac_matrices
               CALL cp_cfm_create(adjoint_k(ikp, imatrix), struct_primitive_columns)
               CALL cp_cfm_copy_general(adjoint_one_k(imatrix), adjoint_k(ikp, imatrix), &
                                        x2c_kpoints%para_env_kp)
            END DO
         ELSE IF (PRESENT(spin_orbit_rs)) THEN
            DO alpha = 1, 3
               CALL rskp_transform_evaluate(transform_so, alpha, ik, x2c_kpoints%xkp, &
                                            cfm=w_so_k(alpha))
            END DO
            CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                     contraction_matrix, correction_one_k, w_so=w_so_k, &
                                     spin_orbit=spin_orbit_one_k)
            DO alpha = 1, 3
               CALL cp_cfm_create(spin_orbit_k(ikp, alpha), struct_ao_columns)
               CALL cp_cfm_copy_general(spin_orbit_one_k(alpha), spin_orbit_k(ikp, alpha), &
                                        x2c_kpoints%para_env_kp)
            END DO
         ELSE
            CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                     contraction_matrix, correction_one_k)
         END IF
         CALL cp_cfm_create(correction_k(ikp, 1), struct_ao_columns)
         CALL cp_cfm_copy_general(correction_one_k, correction_k(ikp, 1), x2c_kpoints%para_env_kp)
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T41,I8,A,I8,T64,A,F9.1)') &
            "X2C| Decoupling at k-point", ik, " of", x2c_kpoints%nkp, "Time [s]", m_walltime() - t1
      END DO
      CALL rskp_transform_release(transform)
      CALL cp_cfm_release(contraction_matrix)
      CALL cp_cfm_release(correction_one_k)
      DO imatrix = 1, n_dirac_matrices
         CALL cp_cfm_release(operator_k(imatrix))
      END DO
      IF (PRESENT(adjoint_rs)) THEN
         CALL rskp_transform_release(transform_density)
         CALL cp_cfm_release(density_k)
         DO imatrix = 1, n_dirac_matrices
            CALL cp_cfm_release(adjoint_one_k(imatrix))
         END DO
         CALL cp_fm_struct_release(struct_primitive_columns)
      END IF
      IF (PRESENT(spin_orbit_rs)) THEN
         CALL rskp_transform_release(transform_so)
         DO alpha = 1, 3
            CALL cp_cfm_release(w_so_k(alpha))
            CALL cp_cfm_release(spin_orbit_one_k(alpha))
         END DO
      END IF
      CALL cp_fm_struct_release(struct_ao)
      CALL cp_fm_struct_release(struct_ao_columns)
      CALL cp_fm_struct_release(struct_primitive)

      ! Δh_μν(R) = g_AB(R) Σ_k w_k e^(-ik·R) Δh_μν(k), L̃^α_μν(R) likewise
      NULLIFY (struct_all)
      CALL cp_fm_struct_create(struct_all, para_env=para_env, context=blacs_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fmwork(1), struct_all)
      CALL cp_fm_create(fmwork(2), struct_all)
      CALL cp_fm_struct_release(struct_all)
      CALL bvk_wigner_seitz_weights(sab_nl, x2c_kpoints, image_weights)
      tempmat => correction_rs(1, 1)%matrix
      CALL kpoint_density_transform(x2c_kpoints, correction_rs, .FALSE., tempmat, sab_nl, fmwork, &
                                    add_weights=image_weights, cpmat_ext=correction_k)
      CALL cp_cfm_release(correction_k)
      IF (PRESENT(spin_orbit_rs)) THEN
         CALL kpoint_density_transform(x2c_kpoints, spin_orbit_rs, .FALSE., tempmat, sab_nl, &
                                       fmwork, add_weights=image_weights, cpmat_ext=spin_orbit_k)
         CALL cp_cfm_release(spin_orbit_k)
      END IF
      CALL cp_fm_release(fmwork(1))
      CALL cp_fm_release(fmwork(2))

      ! Ḡ^M_pq(R) = Σ_k w_k e^(-ik·R) Ḡ^M_pq(k) with the blocks of S_pq(R), one M after the other
      IF (PRESENT(adjoint_rs)) THEN
         CALL cp_fm_struct_create(struct_all, para_env=para_env, context=blacs_env, &
                                  nrow_global=nprim, ncol_global=nprim)
         CALL cp_fm_create(fmwork(1), struct_all)
         CALL cp_fm_create(fmwork(2), struct_all)
         CALL cp_fm_struct_release(struct_all)
         tempmat => primitive_rs(1, 1)%matrix
         DO imatrix = 1, n_dirac_matrices
            DO img = 1, SIZE(primitive_rs, 2)
               ALLOCATE (adjoint_rs(imatrix, img)%matrix)
               CALL dbcsr_copy(adjoint_rs(imatrix, img)%matrix, primitive_rs(1, img)%matrix)
               CALL dbcsr_set(adjoint_rs(imatrix, img)%matrix, 0.0_dp)
            END DO
            CALL kpoint_density_transform(x2c_kpoints, adjoint_rs(imatrix:imatrix, :), .FALSE., &
                                          tempmat, sab_x2c, fmwork, &
                                          cpmat_ext=adjoint_k(:, imatrix:imatrix))
            DO ikp = 1, kplocal
               CALL cp_cfm_release(adjoint_k(ikp, imatrix))
            END DO
         END DO
         CALL cp_fm_release(fmwork(1))
         CALL cp_fm_release(fmwork(2))
      END IF

      CALL timestop(handle)

   END SUBROUTINE x2c_correction_kpoints

! **************************************************************************************************
!> \brief Layout of a square matrix in which every MPI rank holds whole, neighboring columns.
!> \param matrix_struct layout, released by the caller
!> \param para_env MPI ranks that share the matrix
!> \param n number of rows and columns
! **************************************************************************************************
   SUBROUTINE struct_with_whole_columns(matrix_struct, para_env, n)
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: n

      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env

      NULLIFY (matrix_struct, blacs_env)
      CALL cp_blacs_env_create(blacs_env, para_env, grid_2d=[1, para_env%num_pe])
      CALL cp_fm_struct_create(matrix_struct, para_env=para_env, context=blacs_env, nrow_global=n, &
                               ncol_global=n, nrow_block=n, &
                               ncol_block=(n + para_env%num_pe - 1)/para_env%num_pe, &
                               force_block=.TRUE.)
      CALL cp_blacs_env_release(blacs_env)

   END SUBROUTINE struct_with_whole_columns

! **************************************************************************************************
!> \brief X2C at one k-point, full matrices of one k-point group. In the crystal, diffuse primitive
!>        Gaussians of neighbouring atoms can be nearly linearly dependent although every atom's own
!>        set is orthonormal. The metric of the modified Dirac equation then contains T(k)/(2c^2)
!>        with eigenvalues down to λ_min(S) T/(2c^2), and its Cholesky decomposition loses all
!>        digits of the large components. The equation is therefore solved in the basis of the
!>        eigenvectors U_pi of S_pq(k) with eigenvalues λ_i:
!>
!>          X_pi = U_pi ρ(λ_i),   M'_ij = Σ_pq X*_pi M_pq X_qj   (M = T, V, W).
!>
!>        ρ(λ) = λ^(-1/2), S'_ij = δ_ij, for all but the smallest eigenvalues, for which ρ goes
!>        smoothly to zero (smooth_inverse_sqrt); the combinations with ρ = 0 are left out. In
!>        between, the matrix elements of a combination are reduced smoothly (X^† S X is not
!>        exactly the unit matrix), while the modified Dirac equation keeps the metric δ_ij. With
!>        the eigenvectors K of T'_ij, X is then replaced by X_pi = Σ_j U_pj ρ(λ_j) K_ji, so that
!>        T'_ij = κ_i δ_ij. The small component of a combination with κ_i close to zero is left
!>        out (dirac_equation_kinetic_eigenbasis); the combination keeps its nonrelativistic
!>        kinetic energy, which is not part of Δh.
!>        In the atomic orbitals,
!>
!>          Δh_μν = Σ_ij D_μi Δh'_ij D*_νj,   D_μi = Σ_pq C_pμ S_pq X_qi,
!>
!>        and the spin-orbit matrices with B'_ij of dirac_equation_kinetic_eigenbasis,
!>
!>          L̃^α_μν = -Σ_pq F*_pμ W^α_pq F_qν/(4c^2),   F_pν = Σ_ij X_pi B'_ij D*_νj.
!>
!>        All steps are smooth functions of S, T, V, W, whose derivatives give the forces.
!> \param s S_pq(k)
!> \param t T_pq(k)
!> \param v V_pq(k)
!> \param w W_pq(k)
!> \param contraction C_pμ
!> \param correction Δh_μν(k)
!> \param density P_μν(k), for forces
!> \param adjoint Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W of the primitive Gaussians, for forces
!> \param w_so W^α_pq(k) = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q>(k), α = x, y, z, for spin-orbit matrices
!> \param spin_orbit L̃^α_μν(k); not with forces
! **************************************************************************************************
   SUBROUTINE x2c_correction_at_k(s, t, v, w, contraction, correction, density, adjoint, w_so, &
                                  spin_orbit)
      TYPE(cp_cfm_type), INTENT(IN)                      :: s, t, v, w, contraction
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: correction
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: density
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: adjoint
      TYPE(cp_cfm_type), DIMENSION(3), INTENT(IN), &
         OPTIONAL                                        :: w_so
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: spin_orbit

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_at_k'

      INTEGER                                            :: alpha, handle, imatrix, m, n, nao
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:) :: energies, inverse_sqrt_kinetic, &
         inverse_sqrt_kinetic_derivative, inverse_sqrt_overlap, inverse_sqrt_overlap_derivative, &
         kinetic_eigenvalues, s_eig
      TYPE(cp_cfm_type) :: correction_m, density_m, density_times_d, eigenvectors, &
         kinetic_eigenbasis, kinetic_vectors, overlap_ao_x, overlap_eigenbasis, s_vec, &
         small_component_ao, small_component_map, t_m, v_m, w_m, work_ao, work_n, work_nm
      TYPE(cp_cfm_type), DIMENSION(n_dirac_matrices-1)   :: adjoint_tvw
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao_m, struct_m, struct_n, &
                                                            struct_nm

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(s, nrow_global=n, matrix_struct=struct_n)
      CALL cp_cfm_get_info(correction, nrow_global=nao)
      NULLIFY (struct_ao_m, struct_m, struct_nm)

      ! X = U ρ(λ) of the m eigenvalues of S(k) with ρ > 0, eigenvalues in ascending order
      CALL cp_cfm_create(s_vec, struct_n)
      CALL cp_cfm_create(work_n, struct_n)
      ALLOCATE (s_eig(n), inverse_sqrt_overlap(n), inverse_sqrt_overlap_derivative(n))
      CALL cp_cfm_to_cfm(s, work_n)
      CALL cp_cfm_heevd(work_n, s_vec, s_eig)
      CALL cp_cfm_release(work_n)
      CALL smooth_inverse_sqrt(s_eig, overlap_eigenvalue_left_out, overlap_eigenvalue_kept, &
                               inverse_sqrt_overlap, inverse_sqrt_overlap_derivative)
      m = COUNT(inverse_sqrt_overlap > 0.0_dp)
      CALL cp_fm_struct_create(struct_m, template_fmstruct=struct_n, nrow_global=m, ncol_global=m)
      CALL cp_fm_struct_create(struct_nm, template_fmstruct=struct_n, ncol_global=m)
      CALL cp_fm_struct_create(struct_ao_m, template_fmstruct=struct_n, nrow_global=nao, &
                               ncol_global=m)
      CALL cp_cfm_create(overlap_eigenbasis, struct_nm)
      CALL cp_cfm_to_cfm(s_vec, overlap_eigenbasis, m, n - m + 1, 1)
      CALL cp_cfm_column_scale(overlap_eigenbasis, &
                               CMPLX(inverse_sqrt_overlap(n - m + 1:n), 0.0_dp, KIND=dp))
      IF (.NOT. PRESENT(adjoint)) CALL cp_cfm_release(s_vec)

      ! X ← X K with the eigenvectors K of T'_ij, eigenvalues κ_i
      CALL cp_cfm_create(work_nm, struct_nm)
      CALL cp_cfm_create(t_m, struct_m)
      CALL cp_cfm_create(kinetic_vectors, struct_m)
      ALLOCATE (kinetic_eigenvalues(m), energies(2*m))
      CALL matrix_in_basis(t, overlap_eigenbasis, work_nm, t_m)
      CALL cp_cfm_heevd(t_m, kinetic_vectors, kinetic_eigenvalues)
      CALL cp_cfm_release(t_m)
      ALLOCATE (inverse_sqrt_kinetic(m), inverse_sqrt_kinetic_derivative(m))
      CALL smooth_inverse_sqrt(kinetic_eigenvalues, kinetic_energy_no_small_component, &
                               kinetic_energy_full_small_component, inverse_sqrt_kinetic, &
                               inverse_sqrt_kinetic_derivative)
      CALL cp_cfm_create(kinetic_eigenbasis, struct_nm)
      CALL cp_cfm_gemm('N', 'N', n, m, m, z_one, overlap_eigenbasis, kinetic_vectors, &
                       z_zero, kinetic_eigenbasis)
      CALL cp_cfm_release(overlap_eigenbasis)
      IF (.NOT. PRESENT(adjoint)) CALL cp_cfm_release(kinetic_vectors)

      ! D_μi = Σ_pq C_pμ S_pq X_qi, V'_ij, W'_ij
      CALL cp_cfm_create(overlap_ao_x, struct_ao_m)
      CALL cp_cfm_gemm('N', 'N', n, m, n, z_one, s, kinetic_eigenbasis, z_zero, work_nm)
      CALL cp_cfm_gemm('C', 'N', nao, m, n, z_one, contraction, work_nm, z_zero, overlap_ao_x)
      CALL cp_cfm_create(v_m, struct_m)
      CALL cp_cfm_create(w_m, struct_m)
      CALL matrix_in_basis(v, kinetic_eigenbasis, work_nm, v_m)
      CALL matrix_in_basis(w, kinetic_eigenbasis, work_nm, w_m)
      CALL cp_cfm_release(work_nm)
      IF (.NOT. (PRESENT(adjoint) .OR. PRESENT(spin_orbit))) THEN
         CALL cp_cfm_release(kinetic_eigenbasis)
      END IF

      CALL cp_cfm_create(correction_m, struct_m)
      IF (PRESENT(spin_orbit)) THEN
         CALL dirac_equation_kinetic_eigenbasis(kinetic_eigenvalues, inverse_sqrt_kinetic, v_m, &
                                                w_m, eigenvectors, energies, correction_m, &
                                                small_component_map)
      ELSE
         CALL dirac_equation_kinetic_eigenbasis(kinetic_eigenvalues, inverse_sqrt_kinetic, v_m, &
                                                w_m, eigenvectors, energies, correction_m)
      END IF
      CALL cp_cfm_release(v_m)
      IF (.NOT. PRESENT(adjoint)) THEN
         CALL cp_cfm_release(eigenvectors)
         CALL cp_cfm_release(w_m)
      END IF

      ! Δh_μν = Σ_ij D_μi Δh'_ij D*_νj
      CALL cp_cfm_create(work_ao, struct_ao_m)
      CALL cp_cfm_gemm('N', 'N', nao, m, m, z_one, overlap_ao_x, correction_m, z_zero, work_ao)
      CALL cp_cfm_gemm('N', 'C', nao, nao, m, z_one, work_ao, overlap_ao_x, z_zero, correction)
      CALL cp_cfm_release(work_ao)

      ! F_pν = Σ_ij X_pi B'_ij D*_νj, L̃^α_μν = -Σ_pq F*_pμ W^α_pq F_qν/(4c^2)
      IF (PRESENT(spin_orbit)) THEN
         CALL cp_cfm_create(small_component_ao, contraction%matrix_struct)
         CALL cp_cfm_create(work_ao, struct_ao_m)
         CALL cp_cfm_gemm('N', 'C', nao, m, m, z_one, overlap_ao_x, small_component_map, z_zero, &
                          work_ao)
         CALL cp_cfm_gemm('N', 'C', n, nao, m, z_one, kinetic_eigenbasis, work_ao, z_zero, &
                          small_component_ao)
         CALL cp_cfm_release(work_ao)
         CALL cp_cfm_release(small_component_map)
         CALL cp_cfm_create(work_ao, contraction%matrix_struct)
         DO alpha = 1, 3
            CALL cp_cfm_gemm('N', 'N', n, nao, n, z_one, w_so(alpha), small_component_ao, z_zero, &
                             work_ao)
            CALL cp_cfm_gemm('C', 'N', nao, nao, n, &
                             CMPLX(-1.0_dp/(4.0_dp*c_light_au**2), 0.0_dp, KIND=dp), &
                             small_component_ao, work_ao, z_zero, spin_orbit(alpha))
         END DO
         CALL cp_cfm_release(small_component_ao)
         CALL cp_cfm_release(work_ao)
      END IF

      IF (PRESENT(adjoint)) THEN
         ! P'_ij = Σ_μν D*_μi P_μν D_νj
         CALL cp_cfm_create(density_times_d, struct_ao_m)
         CALL cp_cfm_create(density_m, struct_m)
         CALL matrix_in_basis(density, overlap_ao_x, density_times_d, density_m)

         ! derivatives with respect to T'_ij, V'_ij, W'_ij, then to S_pq, T_pq, V_pq, W_pq
         CALL x2c_adjoint_kinetic_eigenbasis(kinetic_eigenvalues, inverse_sqrt_kinetic, &
                                             inverse_sqrt_kinetic_derivative, w_m, density_m, &
                                             eigenvectors, energies, adjoint_tvw)
         CALL cp_cfm_release(density_m)
         CALL cp_cfm_release(eigenvectors)
         CALL cp_cfm_release(w_m)
         CALL x2c_adjoint_primitive_gaussians(s, [t, v, w], contraction, density_times_d, &
                                              correction_m, s_vec, s_eig, inverse_sqrt_overlap, &
                                              inverse_sqrt_overlap_derivative, kinetic_vectors, &
                                              kinetic_eigenbasis, adjoint_tvw, adjoint)
         DO imatrix = 1, n_dirac_matrices - 1
            CALL cp_cfm_release(adjoint_tvw(imatrix))
         END DO
         CALL cp_cfm_release(density_times_d)
         CALL cp_cfm_release(kinetic_vectors)
         CALL cp_cfm_release(s_vec)
      END IF
      CALL cp_cfm_release(correction_m)
      CALL cp_cfm_release(overlap_ao_x)
      IF (PRESENT(adjoint) .OR. PRESENT(spin_orbit)) CALL cp_cfm_release(kinetic_eigenbasis)
      CALL cp_fm_struct_release(struct_ao_m)
      CALL cp_fm_struct_release(struct_m)
      CALL cp_fm_struct_release(struct_nm)

      CALL timestop(handle)

   END SUBROUTINE x2c_correction_at_k

! **************************************************************************************************
!> \brief M'_ij = Σ_pq X*_pi M_pq X_qj
!> \param matrix M_pq
!> \param x X_pi
!> \param matrix_x Σ_q M_pq X_qi
!> \param matrix_in_x M'_ij
! **************************************************************************************************
   SUBROUTINE matrix_in_basis(matrix, x, matrix_x, matrix_in_x)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix, x
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_x, matrix_in_x

      INTEGER                                            :: m, n

      CALL cp_cfm_get_info(x, nrow_global=n, ncol_global=m)
      CALL cp_cfm_gemm('N', 'N', n, m, n, z_one, matrix, x, z_zero, matrix_x)
      CALL cp_cfm_gemm('C', 'N', m, m, n, z_one, x, matrix_x, z_zero, matrix_in_x)

   END SUBROUTINE matrix_in_basis

! **************************************************************************************************
!> \brief X2C at one k-point in the basis in which the kinetic energy is diagonal, with metric δ_ij,
!>        T'_ij = κ_i δ_ij. With the small components scaled by (κ_i/(2c^2))^(1/2) the
!>        modified Dirac equation is an ordinary Hermitian eigenvalue problem,
!>
!>          [ V'_ij                     c 2^(1/2) κ_i g_i δ_ij       ] [C_L]   [C_L]
!>          [ c 2^(1/2) κ_i g_i δ_ij    g_i W'_ij g_j/2 - 2c^2 δ_ij  ] [C_S] = [C_S] ε,
!>
!>        with g_i = g(κ_i), which is κ_i^(-1/2) (smooth_inverse_sqrt) but goes smoothly to zero for
!>        small κ_i: a function with g_i = 0 has no small component, its row and column of the
!>        lower right block are zero except for -2c^2, one of the negative energies. Its kinetic
!>        energy in the equation is t_i = (κ_i g_i)^2, equal to κ_i above the transition.
!>
!>          h^X2C = A ε_+ A^†,   A = C_L (C_L^† C_L)^(-1/2),
!>
!>        C_L, C_S, ε_+: large and scaled small components and energies of the positive-energy
!>        solutions.
!> \param kinetic_eigenvalues κ_i
!> \param inverse_sqrt_kinetic g_i
!> \param v V'_ij(k)
!> \param w W'_ij(k)
!> \param eigenvectors all solutions (C_L, C_S), negative energies first; created here
!> \param energies ε of all solutions
!> \param correction h^X2C_ij(k) - t_i δ_ij - V'_ij(k)
!> \param small_component_map B'_ij = c 2^(1/2) g_i [C_S A^†]_ij, for spin-orbit matrices; maps the
!>        coefficients of a two-component orbital to those of its small component (X R in the
!>        usual notation of X2C); created here
! **************************************************************************************************
   SUBROUTINE dirac_equation_kinetic_eigenbasis(kinetic_eigenvalues, inverse_sqrt_kinetic, v, w, &
                                                eigenvectors, energies, correction, &
                                                small_component_map)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: kinetic_eigenvalues, inverse_sqrt_kinetic
      TYPE(cp_cfm_type), INTENT(IN)                      :: v, w
      TYPE(cp_cfm_type), INTENT(OUT)                     :: eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: energies
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: correction
      TYPE(cp_cfm_type), INTENT(OUT), OPTIONAL           :: small_component_map

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dirac_equation_kinetic_eigenbasis'

      INTEGER                                            :: col, handle, i, j, k, n, n_dependent, &
                                                            ncol_local, nrow_local, row
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: c2
      TYPE(cp_blacs_env_type), POINTER                   :: context
      TYPE(cp_cfm_type)                                  :: a, dirac, work_n
      TYPE(cp_fm_struct_type), POINTER                   :: struct_2n, struct_n

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(w, nrow_global=n, matrix_struct=struct_n)
      context => struct_n%context
      c2 = c_light_au**2

      ! Dirac matrix: V', g W' g/2 - 2c^2 and c 2^(1/2) κ g in the two other blocks
      NULLIFY (struct_2n)
      CALL cp_fm_struct_create(struct_2n, template_fmstruct=struct_n, nrow_global=2*n, &
                               ncol_global=2*n)
      CALL cp_cfm_create(dirac, struct_2n, set_zero=.TRUE.)
      CALL cp_cfm_to_cfm_submat_general(v, dirac, n, n, 1, 1, 1, 1, context)
      CALL cp_cfm_to_cfm_submat_general(w, dirac, n, n, 1, 1, n + 1, n + 1, context)
      CALL cp_cfm_get_info(dirac, nrow_local=nrow_local, ncol_local=ncol_local, &
                           row_indices=row_indices, col_indices=col_indices)
      DO j = 1, ncol_local
         col = col_indices(j)
         DO i = 1, nrow_local
            row = row_indices(i)
            IF (row > n .AND. col > n) THEN
               dirac%local_data(i, j) = 0.5_dp*inverse_sqrt_kinetic(row - n)* &
                                        inverse_sqrt_kinetic(col - n)*dirac%local_data(i, j)
               IF (row == col) dirac%local_data(i, j) = dirac%local_data(i, j) - 2.0_dp*c2
            ELSE IF (ABS(row - col) == n) THEN
               k = MIN(row, col)
               dirac%local_data(i, j) = SQRT(2.0_dp*c2)*kinetic_eigenvalues(k)* &
                                        inverse_sqrt_kinetic(k)
            END IF
         END DO
      END DO
      CALL cp_cfm_create(eigenvectors, struct_2n)
      CALL cp_fm_struct_release(struct_2n)
      CALL cp_cfm_heevd(dirac, eigenvectors, energies)
      CALL cp_cfm_release(dirac)

      ! A = C_L (C_L^† C_L)^(-1/2), C_L = rows 1..n, columns n+1..2n of the eigenvectors
      CALL cp_cfm_create(a, struct_n)
      CALL cp_cfm_create(work_n, struct_n)
      CALL cp_cfm_gemm('C', 'N', n, n, n, z_one, eigenvectors, eigenvectors, z_zero, work_n, &
                       a_first_col=n + 1, a_first_row=1, b_first_col=n + 1, b_first_row=1)
      CALL cp_cfm_power(work_n, work=a, exponent=-0.5_dp, threshold=0.0_dp, n_dependent=n_dependent)
      IF (n_dependent > 0) CPABORT("X2C: large components are linearly dependent")
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, eigenvectors, work_n, z_zero, a, &
                       a_first_col=n + 1, a_first_row=1)

      ! h^X2C - t - V' with h^X2C = A ε_+ A^†
      CALL cp_cfm_column_scale(work_n, CMPLX(energies(n + 1:2*n), 0.0_dp, KIND=dp), source=a)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work_n, a, z_zero, correction)
      CALL cp_cfm_scale_and_add(z_one, correction, -z_one, v)
      CALL cp_cfm_get_info(correction, nrow_local=nrow_local, ncol_local=ncol_local, &
                           row_indices=row_indices, col_indices=col_indices)
      DO j = 1, ncol_local
         DO i = 1, nrow_local
            IF (row_indices(i) == col_indices(j)) correction%local_data(i, j) = &
               correction%local_data(i, j) - &
               (kinetic_eigenvalues(row_indices(i))*inverse_sqrt_kinetic(row_indices(i)))**2
         END DO
      END DO

      ! B' = c 2^(1/2) g C_S A^†, C_S = rows n+1..2n, columns n+1..2n of the eigenvectors
      IF (PRESENT(small_component_map)) THEN
         CALL cp_cfm_create(small_component_map, struct_n)
         CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, eigenvectors, a, z_zero, small_component_map, &
                          a_first_col=n + 1, a_first_row=n + 1)
         DO j = 1, ncol_local
            DO i = 1, nrow_local
               small_component_map%local_data(i, j) = &
                  SQRT(2.0_dp*c2)*inverse_sqrt_kinetic(row_indices(i))* &
                  small_component_map%local_data(i, j)
            END DO
         END DO
      END IF

      CALL cp_cfm_release(a)
      CALL cp_cfm_release(work_n)

      CALL timestop(handle)

   END SUBROUTINE dirac_equation_kinetic_eigenbasis

! **************************************************************************************************
!> \brief x^(-1/2) that goes smoothly to zero for small x, and its derivative,
!>
!>          g(x) = θ x^(-1/2),   θ = y^3 (10 - 15y + 6y^2),   y = ln(x/x_0)/ln(x_1/x_0),
!>
!>        with θ = 0 below x_0 and θ = 1 above x_1. θ is the polynomial of lowest degree with
!>        θ' = θ'' = 0 at y = 0 and y = 1, so that energy and forces are smooth when an eigenvalue x
!>        passes x_0 or x_1 as atoms or cell change.
!> \param x eigenvalue of the overlap matrix or of the kinetic energy
!> \param x_zero x_0
!> \param x_full x_1
!> \param inverse_sqrt g(x)
!> \param derivative g'(x)
! **************************************************************************************************
   ELEMENTAL SUBROUTINE smooth_inverse_sqrt(x, x_zero, x_full, inverse_sqrt, derivative)
      REAL(KIND=dp), INTENT(IN)                          :: x, x_zero, x_full
      REAL(KIND=dp), INTENT(OUT)                         :: inverse_sqrt, derivative

      REAL(KIND=dp)                                      :: theta, theta_derivative, x_positive, y

      x_positive = MAX(x, x_zero)
      y = MIN(LOG(x_positive/x_zero)/LOG(x_full/x_zero), 1.0_dp)
      theta = y**3*(10.0_dp - 15.0_dp*y + 6.0_dp*y**2)
      inverse_sqrt = theta/SQRT(x_positive)
      theta_derivative = 30.0_dp*y**2*(1.0_dp - y)**2/(x_positive*LOG(x_full/x_zero))
      derivative = (theta_derivative - 0.5_dp*theta/x_positive)/SQRT(x_positive)

   END SUBROUTINE smooth_inverse_sqrt

! **************************************************************************************************
!> \brief Derivatives of E = Re Tr[P' (h^X2C - t(T') - V')] with respect to T', V', W' (reverse
!>        mode) in the basis of dirac_equation_kinetic_eigenbasis, T'_ij = κ_i δ_ij,
!>
!>          dE = Re Tr[Ḡ^T' dT' + Ḡ^V' dV' + Ḡ^W' dW'].
!>
!>        H^D is the matrix of the modified Dirac equation with the solutions C_+ and C_- of
!>        positive and negative energies ε_+ and ε_-; C_L, C_S are their large and small
!>        components. Its kinetic energy is t(κ) = (κ g(κ))^2. With
!>
!>          Λ = (C_L+^† C_L+)^(1/2),   A = C_L+ Λ^-1,   h^X2C = A ε_+ A^†,   p = A^† P' A,
!>
!>        first-order perturbation theory for C_+ and ε_+ gives the derivative with respect to H^D,
!>        d Re Tr[P' h^X2C] = Re Tr[Ḡ^D dH^D],
!>
!>          Ḡ^D = C_+ p C_+^† + (C_+ J C_-^† + h.c.)/2,
!>          J_ab = 2 [Z A^† C_L-]_ab/(ε_+a - ε_-b),   Λ Z + Z Λ = ε_+ p - p ε_+.
!>
!>        The auxiliary matrix Z replaces the derivative of Λ; its equation is solved with the
!>        eigenvectors O of Λ = O l O^†.
!> \param kinetic_eigenvalues κ_i
!> \param inverse_sqrt_kinetic g(κ_i)
!> \param inverse_sqrt_kinetic_derivative g'(κ_i)
!> \param w W'_ij
!> \param density P'_ij
!> \param eigenvectors C_L (rows 1..n) and C_S (rows n+1..2n), negative energies first
!> \param energies ε of all solutions
!> \param adjoint_tvw Ḡ^T', Ḡ^V', Ḡ^W'; created here
! **************************************************************************************************
   SUBROUTINE x2c_adjoint_kinetic_eigenbasis(kinetic_eigenvalues, inverse_sqrt_kinetic, &
                                             inverse_sqrt_kinetic_derivative, w, density, &
                                             eigenvectors, energies, adjoint_tvw)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN) :: kinetic_eigenvalues, inverse_sqrt_kinetic, &
         inverse_sqrt_kinetic_derivative
      TYPE(cp_cfm_type), INTENT(IN)                      :: w, density, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: energies
      TYPE(cp_cfm_type), DIMENSION(n_dirac_matrices-1), &
         INTENT(OUT)                                     :: adjoint_tvw

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_adjoint_kinetic_eigenbasis'

      INTEGER                                            :: handle, i, imatrix, j, n, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: c2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: l, sqrt_derivative, sqrt_kinetic
      TYPE(cp_cfm_type)                                  :: a_o, adjoint_ls_sl, adjoint_ss, &
                                                            j_pos_neg, l_vec, p, q, work, work2
      TYPE(cp_fm_struct_type), POINTER                   :: struct_2n_n, struct_n

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(density, nrow_global=n, matrix_struct=struct_n, nrow_local=nrow_local, &
                           ncol_local=ncol_local, row_indices=row_indices, col_indices=col_indices)
      c2 = c_light_au**2
      CALL cp_cfm_create(a_o, struct_n)
      CALL cp_cfm_create(j_pos_neg, struct_n)
      CALL cp_cfm_create(l_vec, struct_n)
      CALL cp_cfm_create(p, struct_n)
      CALL cp_cfm_create(work, struct_n)
      CALL cp_cfm_create(work2, struct_n)

      ! C_L+^† C_L+ = O l^2 O^†, A O = C_L+ O l^-1, O^† p O = (A O)^† P' A O
      ALLOCATE (l(n))
      CALL cp_cfm_gemm('C', 'N', n, n, n, z_one, eigenvectors, eigenvectors, z_zero, work, &
                       a_first_col=n + 1, a_first_row=1, b_first_col=n + 1, b_first_row=1)
      CALL cp_cfm_heevd(work, l_vec, l)
      l(:) = SQRT(l)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, eigenvectors, l_vec, z_zero, a_o, &
                       a_first_col=n + 1, a_first_row=1)
      CALL cp_cfm_column_scale(a_o, CMPLX(1.0_dp/l, 0.0_dp, KIND=dp))
      CALL matrix_in_basis(density, a_o, work, p)

      ! [O^† Z O]_ij = [(O^† ε_+ O) (O^† p O) - h.c.]_ij/(l_i + l_j), in work2
      CALL cp_cfm_transpose(l_vec, 'C', work)
      CALL cp_cfm_column_scale(work, CMPLX(energies(n + 1:2*n), 0.0_dp, KIND=dp))
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, work, l_vec, z_zero, work2)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, work2, p, z_zero, work)
      CALL cp_cfm_transpose(work, 'C', work2)
      DO j = 1, ncol_local
         DO i = 1, nrow_local
            work2%local_data(i, j) = (work%local_data(i, j) - work2%local_data(i, j))/ &
                                     (l(row_indices(i)) + l(col_indices(j)))
         END DO
      END DO

      ! J_ab = 2 [O (O^† Z O) (A O)^† C_L-]_ab/(ε_+a - ε_-b)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, l_vec, work2, z_zero, work)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, a_o, z_zero, work2)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_two, work2, eigenvectors, z_zero, j_pos_neg)
      DO j = 1, ncol_local
         DO i = 1, nrow_local
            j_pos_neg%local_data(i, j) = j_pos_neg%local_data(i, j)/ &
                                         (energies(n + row_indices(i)) - energies(col_indices(j)))
         END DO
      END DO
      CALL cp_cfm_release(a_o)

      ! p = O (O^† p O) O^†, Q = C_+ p + C_- J^†, so that Ḡ^D = (C_+ Q^† + h.c.)/2
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, l_vec, p, z_zero, work)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, l_vec, z_zero, p)
      CALL cp_cfm_release(l_vec)
      NULLIFY (struct_2n_n)
      CALL cp_fm_struct_create(struct_2n_n, template_fmstruct=struct_n, nrow_global=2*n)
      CALL cp_cfm_create(q, struct_2n_n)
      CALL cp_fm_struct_release(struct_2n_n)
      CALL cp_cfm_gemm('N', 'N', 2*n, n, n, z_one, eigenvectors, p, z_zero, q, &
                       a_first_col=n + 1, a_first_row=1)
      CALL cp_cfm_gemm('N', 'C', 2*n, n, n, z_one, eigenvectors, j_pos_neg, z_one, q)
      CALL cp_cfm_release(j_pos_neg)
      CALL cp_cfm_release(p)

      ! blocks LL (in Ḡ^V'), LS + SL and SS of Ḡ^D; the Hermitian part of LS + SL is taken at the
      ! end
      DO imatrix = 1, n_dirac_matrices - 1
         CALL cp_cfm_create(adjoint_tvw(imatrix), struct_n)
      END DO
      CALL cp_cfm_create(adjoint_ls_sl, struct_n)
      CALL cp_cfm_create(adjoint_ss, struct_n)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, eigenvectors, q, z_zero, adjoint_tvw(2), &
                       a_first_col=n + 1, a_first_row=1)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, eigenvectors, q, z_zero, adjoint_ls_sl, &
                       a_first_col=n + 1, a_first_row=1, b_first_col=1, b_first_row=n + 1)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, eigenvectors, q, z_one, adjoint_ls_sl, &
                       a_first_col=n + 1, a_first_row=n + 1)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, eigenvectors, q, z_zero, adjoint_ss, &
                       a_first_col=n + 1, a_first_row=n + 1, b_first_col=1, b_first_row=n + 1)
      CALL cp_cfm_release(q)
      CALL cp_cfm_hermitian_part(adjoint_ss, work)

      ! with g = inverse_sqrt_kinetic and r = sqrt_kinetic,
      ! H^D_LL = V', H^D_LS = c 2^(1/2) r(T'), H^D_SS = g(T') W' g(T')/2 - 2c^2 with
      ! r(κ) = κ g(κ), t(κ) = r(κ)^2:
      !   Ḡ^V' = Ḡ^D_LL - P',
      !   Ḡ^W'_ij = g_i Ḡ^D_SS,ij g_j/2,
      !   Ḡ^T' = sum of the derivatives with respect to
      !      g(T'):  (W' g Ḡ^D_SS + h.c.)/2,
      !      r(T'):  c 2^(1/2) (Ḡ^D_LS + Ḡ^D_SL),
      !      t(T'):  -P',
      !   each multiplied by the divided differences of its function of κ
      ALLOCATE (sqrt_kinetic(n), sqrt_derivative(n))
      sqrt_kinetic(:) = kinetic_eigenvalues*inverse_sqrt_kinetic
      sqrt_derivative(:) = inverse_sqrt_kinetic + &
                           kinetic_eigenvalues*inverse_sqrt_kinetic_derivative
      CALL cp_cfm_scale_and_add(z_one, adjoint_tvw(2), -z_one, density)
      DO j = 1, ncol_local
         DO i = 1, nrow_local
            adjoint_ss%local_data(i, j) = inverse_sqrt_kinetic(row_indices(i))* &
                                          adjoint_ss%local_data(i, j)
            adjoint_tvw(3)%local_data(i, j) = 0.5_dp*adjoint_ss%local_data(i, j)* &
                                              inverse_sqrt_kinetic(col_indices(j))
         END DO
      END DO
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, w, adjoint_ss, z_zero, adjoint_tvw(1))
      CALL cp_cfm_release(adjoint_ss)
      CALL scale_by_divided_differences(adjoint_tvw(1), kinetic_eigenvalues, inverse_sqrt_kinetic, &
                                        inverse_sqrt_kinetic_derivative)
      CALL scale_by_divided_differences(adjoint_ls_sl, kinetic_eigenvalues, sqrt_kinetic, &
                                        sqrt_derivative)
      CALL cp_cfm_to_cfm(density, work2)
      CALL scale_by_divided_differences(work2, kinetic_eigenvalues, sqrt_kinetic**2, &
                                        2.0_dp*sqrt_kinetic*sqrt_derivative)
      CALL cp_cfm_scale_and_add(z_one, adjoint_tvw(1), &
                                CMPLX(SQRT(2.0_dp*c2), 0.0_dp, KIND=dp), adjoint_ls_sl)
      CALL cp_cfm_scale_and_add(z_one, adjoint_tvw(1), -z_one, work2)
      CALL cp_cfm_hermitian_part(adjoint_tvw(1), work)
      CALL cp_cfm_hermitian_part(adjoint_tvw(2), work)

      CALL cp_cfm_release(adjoint_ls_sl)
      CALL cp_cfm_release(work)
      CALL cp_cfm_release(work2)

      CALL timestop(handle)

   END SUBROUTINE x2c_adjoint_kinetic_eigenbasis

! **************************************************************************************************
!> \brief Derivatives of E(k) = Re Tr[P(k) Δh(k)] with respect to the matrices of the primitive
!>        Gaussians from those with respect to T', V', W' in the basis X of x2c_correction_at_k,
!>
!>          Ḡ^M_pq = Σ_ij X_pi Ḡ^M'_ij X*_qj   (M = T, V, W),
!>          Ḡ^S = N^S X^† + U {[U^† G^X K^†] ∘ Γ} U^† + h.c.,
!>          N^S = C P D Δh',   G^X = Σ_M M X Ḡ^M' + S N^S,
!>
!>        where X = U ρ(λ) K with the n x n eigenvectors U of S and the m x m eigenvectors K of
!>        the kinetic energy; ρ(λ) is an n x m matrix with the values ρ_i > 0 of the last m
!>        eigenvalues on its diagonal, and D = C^T S X. The first term of Ḡ^S is the change of S
!>        in D, the second one that of ρ(S) with Γ_ij = (ρ_i - ρ_j)/(λ_i - λ_j). The m columns of
!>        U^† G^X K^† belong to the combinations with ρ > 0 and are supplemented by n - m columns
!>        of zeros. All n rows are needed: they couple to the combinations that are left out.
!> \param s S_pq(k)
!> \param tvw T_pq(k), V_pq(k), W_pq(k)
!> \param contraction C_pμ
!> \param density_times_d Σ_ν P_μν D_νi
!> \param correction_m Δh'_ij
!> \param s_vec U
!> \param s_eig λ
!> \param inverse_sqrt_overlap ρ(λ)
!> \param inverse_sqrt_overlap_derivative ρ'(λ)
!> \param kinetic_vectors K
!> \param kinetic_eigenbasis X_pi
!> \param adjoint_tvw Ḡ^T', Ḡ^V', Ḡ^W'
!> \param adjoint Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W
! **************************************************************************************************
   SUBROUTINE x2c_adjoint_primitive_gaussians(s, tvw, contraction, density_times_d, correction_m, &
                                              s_vec, s_eig, inverse_sqrt_overlap, &
                                              inverse_sqrt_overlap_derivative, kinetic_vectors, &
                                              kinetic_eigenbasis, adjoint_tvw, adjoint)
      TYPE(cp_cfm_type), INTENT(IN)                      :: s
      TYPE(cp_cfm_type), DIMENSION(n_dirac_matrices-1), &
         INTENT(IN)                                      :: tvw
      TYPE(cp_cfm_type), INTENT(IN)                      :: contraction, density_times_d, &
                                                            correction_m, s_vec
      REAL(KIND=dp), DIMENSION(:), INTENT(IN) :: s_eig, inverse_sqrt_overlap, &
         inverse_sqrt_overlap_derivative
      TYPE(cp_cfm_type), INTENT(IN)                      :: kinetic_vectors, kinetic_eigenbasis
      TYPE(cp_cfm_type), DIMENSION(n_dirac_matrices-1), &
         INTENT(IN)                                      :: adjoint_tvw
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT)     :: adjoint

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_adjoint_primitive_gaussians'

      INTEGER                                            :: handle, imatrix, m, n, nao
      TYPE(cp_cfm_type)                                  :: g_rho, g_x, n_s, work, work_nm

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(kinetic_eigenbasis, nrow_global=n, ncol_global=m)
      CALL cp_cfm_get_info(density_times_d, nrow_global=nao)
      CALL cp_cfm_create(g_x, kinetic_eigenbasis%matrix_struct)
      CALL cp_cfm_create(n_s, kinetic_eigenbasis%matrix_struct)
      CALL cp_cfm_create(work_nm, kinetic_eigenbasis%matrix_struct)

      ! N^S = C (P D) Δh'
      CALL cp_cfm_gemm('N', 'N', n, m, nao, z_one, contraction, density_times_d, z_zero, work_nm)
      CALL cp_cfm_gemm('N', 'N', n, m, m, z_one, work_nm, correction_m, z_zero, n_s)

      ! Ḡ^M = X Ḡ^M' X^†, G^X = S N^S + Σ_M M X Ḡ^M'
      CALL cp_cfm_gemm('N', 'N', n, m, n, z_one, s, n_s, z_zero, g_x)
      DO imatrix = 1, n_dirac_matrices - 1
         CALL cp_cfm_gemm('N', 'N', n, m, m, z_one, kinetic_eigenbasis, adjoint_tvw(imatrix), &
                          z_zero, work_nm)
         CALL cp_cfm_gemm('N', 'C', n, n, m, z_one, work_nm, kinetic_eigenbasis, z_zero, &
                          adjoint(imatrix + 1))
         CALL cp_cfm_gemm('N', 'N', n, m, n, z_one, tvw(imatrix), work_nm, z_one, g_x)
      END DO

      ! 2 U^† G^X K^† in the columns n-m+1..n, the combinations with ρ > 0; the factor of two
      ! and the Hermitian part at the end are the "+ h.c."
      CALL cp_cfm_create(g_rho, s%matrix_struct, set_zero=.TRUE.)
      CALL cp_cfm_create(work, s%matrix_struct)
      CALL cp_cfm_gemm('N', 'C', n, m, m, z_one, g_x, kinetic_vectors, z_zero, work_nm)
      CALL cp_cfm_gemm('C', 'N', n, m, n, z_two, s_vec, work_nm, z_zero, g_rho, &
                       c_first_col=n - m + 1, c_first_row=1)
      CALL scale_by_divided_differences(g_rho, s_eig, inverse_sqrt_overlap, &
                                        inverse_sqrt_overlap_derivative)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, s_vec, g_rho, z_zero, work)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, s_vec, z_zero, adjoint(1))
      CALL cp_cfm_gemm('N', 'C', n, n, m, z_two, n_s, kinetic_eigenbasis, z_one, adjoint(1))
      CALL cp_cfm_hermitian_part(adjoint(1), work)

      CALL cp_cfm_release(g_rho)
      CALL cp_cfm_release(g_x)
      CALL cp_cfm_release(n_s)
      CALL cp_cfm_release(work)
      CALL cp_cfm_release(work_nm)

      CALL timestop(handle)

   END SUBROUTINE x2c_adjoint_primitive_gaussians

! **************************************************************************************************
!> \brief matrix_ij -> Γ_ij matrix_ij, Γ_ij = [f(a_i) - f(a_j)]/(a_i - a_j): derivative of a
!>        function f(A) of a Hermitian matrix A in reverse mode, in the basis of the eigenvectors
!>        of A (Daleckii and Krein)
!> \param matrix derivative with respect to f(A) on entry, with respect to A on return
!> \param eigenvalues a_i
!> \param f f(a_i)
!> \param f_derivative f'(a_i), used for (nearly) equal eigenvalues
! **************************************************************************************************
   SUBROUTINE scale_by_divided_differences(matrix, eigenvalues, f, f_derivative)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenvalues, f, f_derivative

      INTEGER                                            :: col, i, j, ncol_local, nrow_local, row
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: difference, divided_difference, scale

      CALL cp_cfm_get_info(matrix, nrow_local=nrow_local, ncol_local=ncol_local, &
                           row_indices=row_indices, col_indices=col_indices)
      DO j = 1, ncol_local
         col = col_indices(j)
         DO i = 1, nrow_local
            row = row_indices(i)
            difference = eigenvalues(row) - eigenvalues(col)
            scale = MAX(ABS(eigenvalues(row)), ABS(eigenvalues(col)))
            IF (ABS(difference) <= equal_eigenvalues_difference*scale) THEN
               divided_difference = 0.5_dp*(f_derivative(row) + f_derivative(col))
            ELSE
               divided_difference = (f(row) - f(col))/difference
            END IF
            matrix%local_data(i, j) = divided_difference*matrix%local_data(i, j)
         END DO
      END DO

   END SUBROUTINE scale_by_divided_differences

! **************************************************************************************************
!> \brief M_μν(R) += Σ_pq C_pμ M̃_pq(R) C_qν for every block of a matrix M̃_pq(R) of the primitive
!>        Gaussians in the cells R of X2C, added to the cell R of the SCF; C is block diagonal in
!>        the atoms, so every DBCSR block (a, b) is contracted on its own, on the rank that owns
!>        it, and sent to the rank that owns the block (A, B) of the atoms. A block (a, b), a < b,
!>        of one atom A also stands for M̃_ba(-R) = M̃_ab(R)^T, added to M_AA(-R). Without C:
!>        M_μν(R) += M̃_μν(R) of a matrix M̃ of the atomic orbitals with the blocks of M.
!> \param qs_env ...
!> \param x2c_kpoints cells R of the X2C matrices (not associated: Γ point)
!> \param nimg number of cells R of the X2C matrices
!> \param matrix_x2c M̃(R), one matrix per cell R of X2C
!> \param matrix_ao M_μν(R), one matrix per cell R of the SCF
!> \param block_atom atom of every block of the primitive Gaussians
!> \param block_kind block kind of every block of the primitive Gaussians
!> \param contraction C_pμ of every block kind
! **************************************************************************************************
   SUBROUTINE add_x2c_matrix_to_scf_cells(qs_env, x2c_kpoints, nimg, matrix_x2c, matrix_ao, &
                                          block_atom, block_kind, contraction)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_x2c, matrix_ao
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: block_atom, block_kind
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: contraction

      INTEGER :: first_img, iatom, ibk, iblock, img, img_ao, img_ao_minus_r, ipass, jatom, jbk, &
         jblock, nao_a, nao_b, nsa, nsb, owner, pos_int, pos_real
      INTEGER, ALLOCATABLE, DIMENSION(:) :: recv_count_int, recv_count_real, recv_displ_int, &
         recv_displ_real, recv_int, send_count_int, send_count_real, send_displ_int, &
         send_displ_real, send_fill_int, send_fill_real, send_int
      INTEGER, DIMENSION(3)                              :: cell
      INTEGER, DIMENSION(:), POINTER                     :: ao_size
      LOGICAL                                            :: found
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: recv_real, send_real
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: block_contracted
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block, block_ao
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(kpoint_type), POINTER                         :: scf_kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL get_qs_env(qs_env, kpoints=scf_kpoints, para_env=para_env)

      ! M̃ in the atomic orbitals: the blocks of M on the same rank
      IF (.NOT. PRESENT(contraction)) THEN
         DO img = 1, nimg
            img_ao = 1
            IF (ASSOCIATED(x2c_kpoints)) THEN
               cell(:) = x2c_kpoints%index_to_cell(:, img)
               img_ao = scf_kpoints%cell_to_index(cell(1), cell(2), cell(3))
            END IF
            CALL dbcsr_iterator_start(iter, matrix_x2c(img)%matrix)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, iatom, jatom, block)
               CALL dbcsr_get_block_p(matrix=matrix_ao(img_ao)%matrix, row=iatom, col=jatom, &
                                      block=block_ao, found=found)
               CPASSERT(found)
               block_ao(:, :) = block_ao(:, :) + block(:, :)
            END DO
            CALL dbcsr_iterator_stop(iter)
         END DO
         RETURN
      END IF

      CALL dbcsr_get_info(matrix_ao(1)%matrix, row_blk_size=ao_size)

      ! pass 1: numbers for every owner of an atom block; pass 2: [A, B, cell of the SCF] and
      ! C_a^T M̃_ab(R) C_b of every block (a, b) of this rank; a few cells R at a time
      ALLOCATE (send_count_int(0:para_env%num_pe - 1), send_count_real(0:para_env%num_pe - 1), &
                send_displ_int(0:para_env%num_pe - 1), send_displ_real(0:para_env%num_pe - 1), &
                send_fill_int(0:para_env%num_pe - 1), send_fill_real(0:para_env%num_pe - 1), &
                recv_count_int(0:para_env%num_pe - 1), recv_count_real(0:para_env%num_pe - 1), &
                recv_displ_int(0:para_env%num_pe - 1), recv_displ_real(0:para_env%num_pe - 1))
      DO first_img = 1, nimg, nimg_per_exchange
         send_count_int(:) = 0
         send_count_real(:) = 0
         DO ipass = 1, 2
            IF (ipass == 2) THEN
               send_displ_int(0) = 0
               send_displ_real(0) = 0
               DO owner = 1, para_env%num_pe - 1
                  send_displ_int(owner) = send_displ_int(owner - 1) + send_count_int(owner - 1)
                  send_displ_real(owner) = send_displ_real(owner - 1) + send_count_real(owner - 1)
               END DO
               ALLOCATE (send_int(SUM(send_count_int)), send_real(SUM(send_count_real)))
               send_fill_int(:) = send_displ_int(:)
               send_fill_real(:) = send_displ_real(:)
            END IF
            DO img = first_img, MIN(first_img + nimg_per_exchange - 1, nimg)
               img_ao = 1
               img_ao_minus_r = 1
               IF (ASSOCIATED(x2c_kpoints)) THEN
                  cell(:) = x2c_kpoints%index_to_cell(:, img)
                  img_ao = scf_kpoints%cell_to_index(cell(1), cell(2), cell(3))
                  img_ao_minus_r = scf_kpoints%cell_to_index(-cell(1), -cell(2), -cell(3))
               END IF
               CALL dbcsr_iterator_start(iter, matrix_x2c(img)%matrix)
               DO WHILE (dbcsr_iterator_blocks_left(iter))
                  CALL dbcsr_iterator_next_block(iter, iblock, jblock, block)
                  iatom = block_atom(iblock)
                  jatom = block_atom(jblock)
                  nao_a = ao_size(iatom)
                  nao_b = ao_size(jatom)
                  CALL dbcsr_get_stored_coordinates(matrix_ao(img_ao)%matrix, iatom, jatom, owner)
                  IF (ipass == 1) THEN
                     send_count_int(owner) = send_count_int(owner) + 3
                     send_count_real(owner) = send_count_real(owner) + nao_a*nao_b
                     IF (iatom == jatom .AND. iblock /= jblock) THEN
                        send_count_int(owner) = send_count_int(owner) + 3
                        send_count_real(owner) = send_count_real(owner) + nao_a*nao_b
                     END IF
                     CYCLE
                  END IF
                  nsa = SIZE(block, 1)
                  nsb = SIZE(block, 2)
                  ibk = block_kind(iblock)
                  jbk = block_kind(jblock)
                  ALLOCATE (block_contracted(nao_a, nao_b))
                  block_contracted(:, :) = MATMUL(TRANSPOSE(contraction(1:nsa, 1:nao_a, ibk)), &
                                                  MATMUL(block, contraction(1:nsb, 1:nao_b, jbk)))
                  send_int(send_fill_int(owner) + 1:send_fill_int(owner) + 3) = &
                     [iatom, jatom, img_ao]
                  send_fill_int(owner) = send_fill_int(owner) + 3
                  send_real(send_fill_real(owner) + 1:send_fill_real(owner) + nao_a*nao_b) = &
                     RESHAPE(block_contracted, [nao_a*nao_b])
                  send_fill_real(owner) = send_fill_real(owner) + nao_a*nao_b
                  IF (iatom == jatom .AND. iblock /= jblock) THEN
                     send_int(send_fill_int(owner) + 1:send_fill_int(owner) + 3) = &
                        [iatom, iatom, img_ao_minus_r]
                     send_fill_int(owner) = send_fill_int(owner) + 3
                     send_real(send_fill_real(owner) + 1:send_fill_real(owner) + nao_a*nao_b) = &
                        RESHAPE(TRANSPOSE(block_contracted), [nao_a*nao_b])
                     send_fill_real(owner) = send_fill_real(owner) + nao_a*nao_b
                  END IF
                  DEALLOCATE (block_contracted)
               END DO
               CALL dbcsr_iterator_stop(iter)
            END DO
         END DO

         CALL para_env%alltoall(send_count_int, recv_count_int, 1)
         CALL para_env%alltoall(send_count_real, recv_count_real, 1)
         recv_displ_int(0) = 0
         recv_displ_real(0) = 0
         DO owner = 1, para_env%num_pe - 1
            recv_displ_int(owner) = recv_displ_int(owner - 1) + recv_count_int(owner - 1)
            recv_displ_real(owner) = recv_displ_real(owner - 1) + recv_count_real(owner - 1)
         END DO
         ALLOCATE (recv_int(SUM(recv_count_int)), recv_real(SUM(recv_count_real)))
         CALL para_env%alltoall(send_int, send_count_int, send_displ_int, &
                                recv_int, recv_count_int, recv_displ_int)
         CALL para_env%alltoall(send_real, send_count_real, send_displ_real, &
                                recv_real, recv_count_real, recv_displ_real)
         DEALLOCATE (send_int, send_real)

         pos_real = 0
         DO pos_int = 0, SIZE(recv_int) - 3, 3
            iatom = recv_int(pos_int + 1)
            jatom = recv_int(pos_int + 2)
            img_ao = recv_int(pos_int + 3)
            CALL dbcsr_get_block_p(matrix=matrix_ao(img_ao)%matrix, row=iatom, col=jatom, &
                                   block=block_ao, found=found)
            CPASSERT(found)
            nao_a = ao_size(iatom)
            nao_b = ao_size(jatom)
            block_ao(:, :) = block_ao(:, :) + &
                             RESHAPE(recv_real(pos_real + 1:pos_real + nao_a*nao_b), [nao_a, nao_b])
            pos_real = pos_real + nao_a*nao_b
         END DO
         DEALLOCATE (recv_int, recv_real)
      END DO

   END SUBROUTINE add_x2c_matrix_to_scf_cells

! **************************************************************************************************
!> \brief Density matrix in the primitive Gaussians, P̃_pq(R) = Σ_μν C_pμ P_μν(R) C_qν, for every
!>        block (a, b) of the primitive matrices, from the block (A, B) of their atoms; the
!>        counterpart of add_x2c_matrix_to_scf_cells for the Darwin term D, so that
!>        Σ_R Σ_μν P_μν(R) D_μν(R) = Σ_R Σ_pq P̃_pq(R) D_pq(R).
!>        P(R) is copied without symmetry first: its blocks (A, B) and (B, A) = P_AB(R)^T then lie
!>        on the two ranks that can own a block (a, b) (DBCSR stores a block of a symmetric
!>        matrix or its transpose, depending on the block numbers).
!> \param qs_env ...
!> \param matrix_p density matrix P_μν(R) (spin, cell R), spin 1 summed over the spins
!> \param x2c_kpoints cells R of the primitive matrices (not associated: Γ point)
!> \param nimg number of cells R of the primitive matrices
!> \param block_atom atom of every block
!> \param block_kind block kind of every block
!> \param contraction C_pμ of every block kind
!> \param density_rs P̃_pq(R)
! **************************************************************************************************
   SUBROUTINE density_matrix_in_primitive_gaussians(qs_env, matrix_p, x2c_kpoints, nimg, &
                                                    block_atom, block_kind, contraction, &
                                                    density_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_p
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_atom, block_kind
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: contraction
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: density_rs

      INTEGER                                            :: iatom, ibk, iblock, img, img_p, jatom, &
                                                            jbk, jblock, nao_a, nao_b, nsa, nsb
      INTEGER, DIMENSION(3)                              :: cell
      LOGICAL                                            :: found
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: block_ab
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block, block_p
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_type)                                   :: density_no_symmetry
      TYPE(kpoint_type), POINTER                         :: scf_kpoints

      CALL get_qs_env(qs_env, kpoints=scf_kpoints)

      DO img = 1, nimg
         img_p = 1
         IF (ASSOCIATED(x2c_kpoints)) THEN
            cell(:) = x2c_kpoints%index_to_cell(:, img)
            img_p = scf_kpoints%cell_to_index(cell(1), cell(2), cell(3))
         END IF
         CALL dbcsr_create(density_no_symmetry, template=matrix_p(1, img_p)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_desymmetrize(matrix_p(1, img_p)%matrix, density_no_symmetry)
         CALL dbcsr_iterator_start(iter, density_rs(img)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, iblock, jblock, block)
            iatom = block_atom(iblock)
            jatom = block_atom(jblock)
            CALL dbcsr_get_block_p(matrix=density_no_symmetry, row=iatom, col=jatom, &
                                   block=block_p, found=found)
            IF (found) THEN
               ALLOCATE (block_ab(SIZE(block_p, 1), SIZE(block_p, 2)))
               block_ab(:, :) = block_p(:, :)
            ELSE
               CALL dbcsr_get_block_p(matrix=density_no_symmetry, row=jatom, col=iatom, &
                                      block=block_p, found=found)
               CPASSERT(found)
               ALLOCATE (block_ab(SIZE(block_p, 2), SIZE(block_p, 1)))
               block_ab(:, :) = TRANSPOSE(block_p(:, :))
            END IF
            nsa = SIZE(block, 1)
            nsb = SIZE(block, 2)
            ibk = block_kind(iblock)
            jbk = block_kind(jblock)
            nao_a = SIZE(block_ab, 1)
            nao_b = SIZE(block_ab, 2)
            block(:, :) = MATMUL(contraction(1:nsa, 1:nao_a, ibk), &
                                 MATMUL(block_ab, TRANSPOSE(contraction(1:nsb, 1:nao_b, jbk))))
            DEALLOCATE (block_ab)
         END DO
         CALL dbcsr_iterator_stop(iter)
         CALL dbcsr_release(density_no_symmetry)
      END DO

   END SUBROUTINE density_matrix_in_primitive_gaussians

! **************************************************************************************************
!> \brief Forces and virial of the X2C correction,
!>
!>          dE/dR_A = Σ_R Σ_pq Σ_M Ḡ^M_pq(R) ∂M_pq(R)/∂R_A,
!>
!>        with the derivatives Ḡ^M of E with respect to M = S, T, V, W (adjoint_rs) and the
!>        Darwin term D, whose derivative is P̃. The background of the Darwin term,
!>        -κ S_pq(R) with κ = π/(2c^2) Σ_A Z_A/Ω, adds -κ P̃ to Ḡ^S and a volume term to the
!>        virial. Two-centre integrals S, T: derivative with respect to A, B by translation;
!>        three-centre integrals V, W, D with the nucleus C: derivatives with respect to A and C,
!>        B by translation. The block pairs are divided over the MPI ranks as in
!>        primitive_matrices_real_space; every owner sends the derivatives Ḡ^M of its blocks
!>        to the rank that computes the pair.
!> \param qs_env ...
!> \param range_basis primitive basis of every block kind
!> \param block_atom atom of every block
!> \param block_kind block kind of every block
!> \param x2c_kpoints cells R of the images; not associated: Γ point
!> \param nimg number of cells R
!> \param sab_x2c neighbor list of the blocks
!> \param primitive_rs S, T, V, W, D, P̃ of the primitive Gaussians for every cell R
!> \param adjoint_rs Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W for every cell R; row 5 is used as work space
! **************************************************************************************************
   SUBROUTINE x2c_forces_and_virial(qs_env, range_basis, block_atom, block_kind, x2c_kpoints, &
                                    nimg, sab_x2c, primitive_rs, adjoint_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: range_basis
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_atom, block_kind
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_x2c
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs, adjoint_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_forces_and_virial'

      INTEGER :: atom_a, dest, handle, iatom, ibk, iblock, icol, ikind, imatrix, img, imy, &
         inucleus, ipair_cell, irow, iset, jatom, jblock, jset, katom, maxco, maxl, mepos, natom, &
         ncoa_c, ncob_c, nkind, nmy_pair_cell, nnuclei, npair_cell, nsa, nsb, nsgf_max, nthread, &
         owner
      INTEGER(KIND=int_8)                                :: numbers_to_send, pos_real
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: my_pos_real, numbers_from_owner
      INTEGER, ALLOCATABLE, DIMENSION(:) :: atom_c, atom_of_kind, count_block, kind_of, my_owner, &
         my_pos_block, recv_count_real, recv_displ_real, send_count_real, send_displ_real, &
         send_fill
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: pair_blocks_cell
      INTEGER, DIMENSION(:), POINTER                     :: block_size
      LOGICAL                                            :: found, use_virial
      REAL(KIND=dp)                                      :: background, darwin_prefactor, &
                                                            energy_background, f0
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: charge_c, nucleus_radius, radius_c, &
                                                            recv_real, send_real, zeff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: fc, gradient, gradient_thread, pair_rab, &
                                                            rac
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dsab, sab, weight, weight_block
      REAL(KIND=dp), DIMENSION(3)                        :: fa, fb, rab
      REAL(KIND=dp), DIMENSION(3, 3)                     :: pv_thread
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block, block_s
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nucleus_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sac_x2c
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, natom=natom, nkind=nkind, particle_set=particle_set, &
                      atomic_kind_set=atomic_kind_set, para_env=para_env, force=force, &
                      virial=virial)
      use_virial = virial%pv_availability .AND. (.NOT. virial%pv_numer)
      CALL screened_nuclei_neighbor_list(qs_env, zeff, nucleus_radius, sac_x2c)

      ! weights of the integrals S, T, V, W, D: Ḡ^S - κ P̃, Ḡ^T, Ḡ^V, Ḡ^W, P̃; volume term of the
      ! background, E_bg = -κ Σ_R Σ_pq P̃_pq(R) S_pq(R) with κ ∝ 1/Ω, of the blocks of this rank
      background = darwin_background_factor(qs_env, zeff)
      energy_background = 0.0_dp
      DO img = 1, nimg
         ALLOCATE (adjoint_rs(darwin_row, img)%matrix)
         CALL dbcsr_copy(adjoint_rs(darwin_row, img)%matrix, primitive_rs(density_row, img)%matrix)
         CALL dbcsr_add(adjoint_rs(1, img)%matrix, primitive_rs(density_row, img)%matrix, &
                        1.0_dp, -background)
         CALL dbcsr_iterator_start(iter, primitive_rs(density_row, img)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, irow, icol, block)
            CALL dbcsr_get_block_p(matrix=primitive_rs(1, img)%matrix, row=irow, col=icol, &
                                   block=block_s, found=found)
            f0 = 2.0_dp
            IF (irow == icol) f0 = 1.0_dp
            energy_background = energy_background - background*f0*SUM(block*block_s)
         END DO
         CALL dbcsr_iterator_stop(iter)
      END DO

      ! the block pairs of this rank (as in primitive_matrices_real_space) and the weights of
      ! their blocks from the owners
      CALL dbcsr_get_info(adjoint_rs(1, 1)%matrix, row_blk_size=block_size)
      CALL neighbor_list_pairs_on_all_ranks(sab_x2c, para_env, pair_blocks_cell, pair_rab)
      npair_cell = SIZE(pair_rab, 2)
      CALL block_pairs_of_this_rank(adjoint_rs(1, 1)%matrix, pair_blocks_cell, block_size, &
                                    para_env, n_primitive_matrices, nmy_pair_cell, my_owner, &
                                    my_pos_block, my_pos_real, count_block, numbers_from_owner)
      ALLOCATE (send_count_real(0:para_env%num_pe - 1), send_displ_real(0:para_env%num_pe - 1), &
                recv_count_real(0:para_env%num_pe - 1), recv_displ_real(0:para_env%num_pe - 1), &
                send_fill(0:para_env%num_pe - 1))
      recv_count_real(:) = INT(numbers_from_owner(:))
      send_count_real(:) = 0
      numbers_to_send = 0
      DO ipair_cell = 1, npair_cell
         irow = MIN(pair_blocks_cell(1, ipair_cell), pair_blocks_cell(2, ipair_cell))
         icol = MAX(pair_blocks_cell(1, ipair_cell), pair_blocks_cell(2, ipair_cell))
         CALL dbcsr_get_stored_coordinates(adjoint_rs(1, 1)%matrix, irow, icol, owner)
         IF (owner /= para_env%mepos) CYCLE
         dest = MOD(ipair_cell - 1, para_env%num_pe)
         numbers_to_send = numbers_to_send + &
                           n_primitive_matrices*block_size(irow)*block_size(icol)
         send_count_real(dest) = send_count_real(dest) + &
                                 n_primitive_matrices*block_size(irow)*block_size(icol)
      END DO
      IF (MAX(numbers_to_send, SUM(numbers_from_owner)) > HUGE(0)) THEN
         CPABORT("X2C forces: more than 2^31 numbers for one MPI rank")
      END IF
      send_displ_real(0) = 0
      recv_displ_real(0) = 0
      DO owner = 1, para_env%num_pe - 1
         send_displ_real(owner) = send_displ_real(owner - 1) + send_count_real(owner - 1)
         recv_displ_real(owner) = recv_displ_real(owner - 1) + recv_count_real(owner - 1)
      END DO
      ALLOCATE (send_real(SUM(send_count_real)), recv_real(SUM(recv_count_real)))
      send_fill(:) = send_displ_real(:)
      DO ipair_cell = 1, npair_cell
         irow = MIN(pair_blocks_cell(1, ipair_cell), pair_blocks_cell(2, ipair_cell))
         icol = MAX(pair_blocks_cell(1, ipair_cell), pair_blocks_cell(2, ipair_cell))
         CALL dbcsr_get_stored_coordinates(adjoint_rs(1, 1)%matrix, irow, icol, owner)
         IF (owner /= para_env%mepos) CYCLE
         dest = MOD(ipair_cell - 1, para_env%num_pe)
         img = 1
         IF (ASSOCIATED(x2c_kpoints)) THEN
            img = x2c_kpoints%cell_to_index(pair_blocks_cell(3, ipair_cell), &
                                            pair_blocks_cell(4, ipair_cell), &
                                            pair_blocks_cell(5, ipair_cell))
         END IF
         DO imatrix = 1, n_primitive_matrices
            CALL dbcsr_get_block_p(matrix=adjoint_rs(imatrix, img)%matrix, row=irow, col=icol, &
                                   block=block, found=found)
            CPASSERT(found)
            send_real(send_fill(dest) + 1:send_fill(dest) + SIZE(block)) = &
               RESHAPE(block, [SIZE(block)])
            send_fill(dest) = send_fill(dest) + SIZE(block)
         END DO
      END DO
      CALL para_env%alltoall(send_real, send_count_real, send_displ_real, &
                             recv_real, recv_count_real, recv_displ_real)
      DEALLOCATE (send_real)
      DO imy = 1, nmy_pair_cell
         my_pos_real(imy) = my_pos_real(imy) + recv_displ_real(my_owner(imy))
      END DO

      ! largest l, block and number of Cartesian primitive functions of one set
      maxl = 0
      nsgf_max = 0
      maxco = 0
      DO ibk = 1, nkind*n_exponent_ranges
         basis_a => range_basis(ibk)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_a)) CYCLE
         maxl = MAX(maxl, MAXVAL(basis_a%lmax))
         nsgf_max = MAX(nsgf_max, basis_a%nsgf)
         DO iset = 1, basis_a%nset
            maxco = MAX(maxco, basis_a%npgf(iset)*ncoset(basis_a%lmax(iset)))
         END DO
      END DO
      ! Hermite Gaussians of screened_nuclei_gradient: order up to l_a + l_b + 3
      CALL init_orbital_pointers(2*maxl + 3)
      CALL init_md_ftable(2*maxl + 3)
      darwin_prefactor = pi/(2.0_dp*c_light_au**2)

      ALLOCATE (gradient(3, natom))
      gradient(:, :) = 0.0_dp
      pv_thread(:, :) = 0.0_dp
      nthread = 1
!$    nthread = omp_get_max_threads()
      CALL neighbor_list_iterator_create(nucleus_iterator, sac_x2c, search=.TRUE., nthread=nthread)

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(nmy_pair_cell, para_env, pair_blocks_cell, pair_rab, particle_set, range_basis, &
!$OMP        block_atom, block_kind, nucleus_iterator, nucleus_radius, zeff, nsgf_max, maxco, &
!$OMP        nkind, ncoset, my_pos_real, recv_real, natom, darwin_prefactor, use_virial, gradient) &
!$OMP PRIVATE(imy, ipair_cell, iblock, jblock, iatom, jatom, ikind, rab, basis_a, basis_b, iset, &
!$OMP         jset, ncoa_c, ncob_c, katom, inucleus, nnuclei, atom_c, charge_c, radius_c, rac, &
!$OMP         nsa, nsb, &
!$OMP         imatrix, pos_real, mepos, f0, fa, fb, fc, weight_block, weight, sab, dsab, &
!$OMP         gradient_thread) &
!$OMP REDUCTION(+:pv_thread)
      mepos = 0
!$    mepos = omp_get_thread_num()
      ! spherical weights of the block pair, Cartesian weights of one pair of sets
      ALLOCATE (weight_block(nsgf_max, nsgf_max, n_primitive_matrices), &
                weight(maxco, maxco, n_primitive_matrices), &
                sab(maxco, maxco, 1), dsab(maxco, maxco, 3), &
                gradient_thread(3, natom))
      gradient_thread(:, :) = 0.0_dp

!$OMP DO SCHEDULE(DYNAMIC)
      DO imy = 1, nmy_pair_cell
         ipair_cell = para_env%mepos + 1 + (imy - 1)*para_env%num_pe
         iblock = pair_blocks_cell(1, ipair_cell)
         jblock = pair_blocks_cell(2, ipair_cell)
         iatom = block_atom(iblock)
         jatom = block_atom(jblock)
         ikind = particle_set(iatom)%atomic_kind%kind_number
         rab(:) = pair_rab(:, ipair_cell)
         basis_a => range_basis(block_kind(iblock))%gto_basis_set
         basis_b => range_basis(block_kind(jblock))%gto_basis_set
         CALL screened_nuclei_of_atom(nucleus_iterator, nkind, ikind, iatom, mepos, zeff, &
                                      nucleus_radius, nnuclei, atom_c, charge_c, radius_c, rac)
         ALLOCATE (fc(3, nnuclei))
         nsa = basis_a%nsgf
         nsb = basis_b%nsgf
         ! a block (a, b), a ≠ b, also stands for the block (b, a) of the other triangle
         f0 = 2.0_dp
         IF (iblock == jblock) f0 = 1.0_dp

         ! spherical weights of S, T, V, W and D in the orientation (a, b) of the pair
         pos_real = my_pos_real(imy)
         DO imatrix = 1, n_primitive_matrices
            IF (iblock <= jblock) THEN
               weight_block(1:nsa, 1:nsb, imatrix) = &
                  RESHAPE(recv_real(pos_real + 1:pos_real + nsa*nsb), [nsa, nsb])
            ELSE
               weight_block(1:nsa, 1:nsb, imatrix) = &
                  TRANSPOSE(RESHAPE(recv_real(pos_real + 1:pos_real + nsa*nsb), [nsb, nsa]))
            END IF
            pos_real = pos_real + nsa*nsb
         END DO
         weight_block(1:nsa, 1:nsb, darwin_row) = darwin_prefactor* &
                                                  weight_block(1:nsa, 1:nsb, darwin_row)

         DO iset = 1, basis_a%nset
            IF (basis_a%npgf(iset) == 0) CYCLE
            ncoa_c = basis_a%npgf(iset)*(ncoset(basis_a%lmax(iset)) - &
                                         ncoset(basis_a%lmin(iset) - 1))
            DO jset = 1, basis_b%nset
               IF (basis_b%npgf(jset) == 0) CYCLE
               ncob_c = basis_b%npgf(jset)*(ncoset(basis_b%lmax(jset)) - &
                                            ncoset(basis_b%lmin(jset) - 1))

               ! Cartesian weights of S, T (functions from l_min) and V, W, D (from l = 0)
               DO imatrix = 1, n_primitive_matrices
                  CALL spherical_weights_to_cartesian(basis_a, basis_b, iset, jset, &
                                                      weight_block(1:nsa, 1:nsb, imatrix), &
                                                      imatrix <= 2, weight(:, :, imatrix))
               END DO

               ! overlap and kinetic energy
               dsab(1:ncoa_c, 1:ncob_c, :) = 0.0_dp
               CALL overlap_ab(basis_a%lmax(iset), basis_a%lmin(iset), basis_a%npgf(iset), &
                               basis_a%pgf_radius(:, iset), basis_a%zet(:, iset), &
                               basis_b%lmax(jset), basis_b%lmin(jset), basis_b%npgf(jset), &
                               basis_b%pgf_radius(:, jset), basis_b%zet(:, jset), &
                               rab, sab=sab(:, :, 1), dab=dsab)
               fa(:) = trace_with_weight(weight(:, :, 1), dsab, ncoa_c, ncob_c)
               dsab(1:ncoa_c, 1:ncob_c, :) = 0.0_dp
               CALL kinetic(basis_a%lmax(iset), basis_a%lmin(iset), basis_a%npgf(iset), &
                            basis_a%pgf_radius(:, iset), basis_a%zet(:, iset), &
                            basis_b%lmax(jset), basis_b%lmin(jset), basis_b%npgf(jset), &
                            basis_b%pgf_radius(:, jset), basis_b%zet(:, jset), &
                            rab, kab=sab(:, :, 1), dab=dsab)
               fa(:) = fa(:) + trace_with_weight(weight(:, :, 2), dsab, ncoa_c, ncob_c)
               gradient_thread(:, iatom) = gradient_thread(:, iatom) + f0*fa(:)
               gradient_thread(:, jatom) = gradient_thread(:, jatom) - f0*fa(:)
               IF (use_virial) CALL virial_pair_force(pv_thread, f0, fa, rab)

               ! V, W and D of all screened nuclei C; virial -Σ_X ∂E/∂R_X (R_X - R_A), X = B, C
               CALL screened_nuclei_gradient(basis_a%lmax(iset), basis_a%npgf(iset), &
                                             basis_a%zet(:, iset), basis_a%pgf_radius(:, iset), &
                                             basis_b%lmax(jset), basis_b%npgf(jset), &
                                             basis_b%zet(:, jset), basis_b%pgf_radius(:, jset), &
                                             rab, screening_exponent, nnuclei, charge_c, radius_c, &
                                             rac, weight(:, :, 3), weight(:, :, 4), &
                                             weight(:, :, darwin_row), fa, fb, fc)
               gradient_thread(:, iatom) = gradient_thread(:, iatom) + f0*fa(:)
               gradient_thread(:, jatom) = gradient_thread(:, jatom) + f0*fb(:)
               IF (use_virial) CALL virial_pair_force(pv_thread, -f0, fb, rab)
               DO inucleus = 1, nnuclei
                  katom = atom_c(inucleus)
                  gradient_thread(:, katom) = gradient_thread(:, katom) + f0*fc(:, inucleus)
                  IF (use_virial) CALL virial_pair_force(pv_thread, -f0, fc(:, inucleus), &
                                                         rac(:, inucleus))
               END DO
            END DO
         END DO
         DEALLOCATE (fc)
      END DO
!$OMP END DO
!$OMP CRITICAL(x2c_forces_critical)
      gradient(:, :) = gradient(:, :) + gradient_thread(:, :)
!$OMP END CRITICAL(x2c_forces_critical)
      DEALLOCATE (weight_block, weight, sab, dsab, gradient_thread)
!$OMP END PARALLEL
      CALL neighbor_list_iterator_release(nucleus_iterator)
      CALL release_neighbor_list_sets(sac_x2c)

      CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, atom_of_kind=atom_of_kind, &
                               kind_of=kind_of)
      DO iatom = 1, natom
         atom_a = atom_of_kind(iatom)
         ikind = kind_of(iatom)
         force(ikind)%kinetic(:, atom_a) = force(ikind)%kinetic(:, atom_a) + gradient(:, iatom)
      END DO
      IF (use_virial) THEN
         DO iatom = 1, 3
            pv_thread(iatom, iatom) = pv_thread(iatom, iatom) + energy_background
         END DO
         virial%pv_ekinetic = virial%pv_ekinetic + pv_thread
         virial%pv_virial = virial%pv_virial + pv_thread
      END IF

      CALL timestop(handle)

   END SUBROUTINE x2c_forces_and_virial

! **************************************************************************************************
!> \brief Weights of the spherical primitive functions of one pair of sets (iset of atom A, jset of
!>        atom B) to Cartesian weights, the transpose of contract_to_spherical:
!>        w^cart_ab = Σ_pq c_ap w_pq c_bq.
!> \param basis_a ...
!> \param basis_b ...
!> \param iset set of atom A
!> \param jset set of atom B
!> \param spherical w_pq of the atom pair, nsgf(a) x nsgf(b)
!> \param compact Cartesian functions from l_min (scon) or from l = 0 (sphi)
!> \param cartesian w^cart_ab of the pair of sets
! **************************************************************************************************
   SUBROUTINE spherical_weights_to_cartesian(basis_a, basis_b, iset, jset, spherical, compact, &
                                             cartesian)
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      INTEGER, INTENT(IN)                                :: iset, jset
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: spherical
      LOGICAL, INTENT(IN)                                :: compact
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: cartesian

      INTEGER                                            :: ncoa, ncob, nsa, nsb, sgfa, sgfb
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: coef_a, coef_b

      IF (compact) THEN
         coef_a => basis_a%scon
         coef_b => basis_b%scon
      ELSE
         coef_a => basis_a%sphi
         coef_b => basis_b%sphi
      END IF
      ncoa = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset))
      IF (compact) ncoa = ncoa - basis_a%npgf(iset)*ncoset(basis_a%lmin(iset) - 1)
      sgfa = basis_a%first_sgf(1, iset)
      nsa = basis_a%nsgf_set(iset)
      ncob = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset))
      IF (compact) ncob = ncob - basis_b%npgf(jset)*ncoset(basis_b%lmin(jset) - 1)
      sgfb = basis_b%first_sgf(1, jset)
      nsb = basis_b%nsgf_set(jset)
      CALL decontraction(spherical(sgfa:sgfa + nsa - 1, sgfb:sgfb + nsb - 1), cartesian, &
                         coef_a(:, sgfa:sgfa + nsa - 1), ncoa, nsa, &
                         coef_b(:, sgfb:sgfb + nsb - 1), ncob, nsb)

   END SUBROUTINE spherical_weights_to_cartesian

! **************************************************************************************************
!> \brief Σ_ab w_ab ∂I_ab/∂X_i, i = x, y, z, for the Cartesian derivatives ∂I_ab/∂X_i of one pair
!>        of sets.
!> \param weight w_ab
!> \param derivatives ∂I_ab/∂X_i
!> \param ncoa ...
!> \param ncob ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION trace_with_weight(weight, derivatives, ncoa, ncob) RESULT(trace)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: weight
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: derivatives
      INTEGER, INTENT(IN)                                :: ncoa, ncob
      REAL(KIND=dp), DIMENSION(3)                        :: trace

      INTEGER                                            :: i

      DO i = 1, 3
         trace(i) = SUM(weight(1:ncoa, 1:ncob)*derivatives(1:ncoa, 1:ncob, i))
      END DO

   END FUNCTION trace_with_weight

! **************************************************************************************************
!> \brief L^α_μν(R) = f_μν L̃^α_μν(R), α = x, y, z, with the screened-nuclear-spin-orbit factor
!>        f_μν = 1 - sqrt(Q(l_μ)/Z_μ) sqrt(Q(l_ν)/Z_ν) for the two-electron spin-orbit terms
!>        (Z_μ, l_μ: nuclear charge of the atom and angular momentum of the atomic orbital ϕ_μ;
!>        Q(l): function screening_charge).
!> \param qs_env ...
!> \param x2c_kpoints cells R of the X2C matrices (not associated: Γ point)
!> \param nimg number of cells R of the X2C matrices
!> \param spin_orbit_rs L̃^α_μν(R) (α, cell R), blocks of atoms A ≤ B
!> \param matrix_t kinetic energy matrix of one cell R, template of the spin-orbit matrices
!> \param sab_nl symmetric neighbor list of the orbital basis that defines the blocks of matrix_t
!> \param soc_matrix_rs L^α_μν(R) (α, cell R of the SCF), allocated here (the matrices of the
!>        previous positions of the atoms are deallocated); k-points: antisymmetric DBCSR
!>        matrices, Γ point only: matrices without symmetry, both as
!>        V_SOC_xyz_from_pseudopotential
! **************************************************************************************************
   SUBROUTINE screened_spin_orbit_matrices(qs_env, x2c_kpoints, nimg, spin_orbit_rs, matrix_t, &
                                           sab_nl, soc_matrix_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: spin_orbit_rs
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_t
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: soc_matrix_rs

      INTEGER                                            :: alpha, iatom, ikind, img, iset, ishell, &
                                                            jatom, jkind, maxsgf, mu, nimages, &
                                                            nkind, nu
      LOGICAL                                            :: do_kpoints
      REAL(KIND=dp)                                      :: zeff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: sqrt_q_over_z
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(all_potential_type), POINTER                  :: all_potential
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: soc_antisymmetric
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, nkind=nkind, particle_set=particle_set, qs_kind_set=qs_kind_set, &
                      dft_control=dft_control, do_kpoints=do_kpoints)
      CALL get_qs_kind_set(qs_kind_set, maxsgf=maxsgf)
      nimages = dft_control%nimages

      ! sqrt(Q(l_μ)/Z_μ) of every atomic orbital ϕ_μ of every kind (every kind has an all-electron
      ! potential: primitive_basis_and_contraction aborts otherwise)
      ALLOCATE (sqrt_q_over_z(maxsgf, nkind))
      sqrt_q_over_z(:, :) = 0.0_dp
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type="ORB", &
                          all_potential=all_potential)
         CALL get_potential(potential=all_potential, zeff=zeff)
         DO iset = 1, orb_basis%nset
            DO ishell = 1, orb_basis%nshell(iset)
               sqrt_q_over_z(orb_basis%first_sgf(ishell, iset):orb_basis%last_sgf(ishell, iset), &
                             ikind) = SQRT(screening_charge(zeff, orb_basis%l(ishell, iset))/zeff)
            END DO
         END DO
      END DO

      ! antisymmetric matrices with the blocks of the kinetic energy matrix T_μν(R), then
      ! L̃^α_μν(R) and the factor f_μν of every element
      NULLIFY (soc_antisymmetric)
      CALL dbcsr_allocate_matrix_set(soc_antisymmetric, 3, nimages)
      DO alpha = 1, 3
         DO img = 1, nimages
            ALLOCATE (soc_antisymmetric(alpha, img)%matrix)
            CALL dbcsr_create(soc_antisymmetric(alpha, img)%matrix, &
                              template=matrix_t, matrix_type=dbcsr_type_antisymmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(soc_antisymmetric(alpha, img)%matrix, sab_nl)
            CALL dbcsr_set(soc_antisymmetric(alpha, img)%matrix, 0.0_dp)
         END DO
         CALL add_x2c_matrix_to_scf_cells(qs_env, x2c_kpoints, nimg, spin_orbit_rs(alpha, :), &
                                          soc_antisymmetric(alpha, :))
         DO img = 1, nimages
            CALL dbcsr_iterator_start(iter, soc_antisymmetric(alpha, img)%matrix)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, iatom, jatom, block)
               ikind = particle_set(iatom)%atomic_kind%kind_number
               jkind = particle_set(jatom)%atomic_kind%kind_number
               DO nu = 1, SIZE(block, 2)
                  DO mu = 1, SIZE(block, 1)
                     block(mu, nu) = block(mu, nu)* &
                                     (1.0_dp - sqrt_q_over_z(mu, ikind)*sqrt_q_over_z(nu, jkind))
                  END DO
               END DO
            END DO
            CALL dbcsr_iterator_stop(iter)
         END DO
      END DO

      ! Γ point only: both triangles in matrices without symmetry, as
      ! V_SOC_xyz_from_pseudopotential
      CALL dbcsr_deallocate_matrix_set(soc_matrix_rs)
      IF (.NOT. do_kpoints) THEN
         CALL dbcsr_allocate_matrix_set(soc_matrix_rs, 3, 1)
         DO alpha = 1, 3
            ALLOCATE (soc_matrix_rs(alpha, 1)%matrix)
            CALL dbcsr_create(soc_matrix_rs(alpha, 1)%matrix, template=matrix_t, &
                              matrix_type=dbcsr_type_no_symmetry)
            CALL dbcsr_desymmetrize(soc_antisymmetric(alpha, 1)%matrix, &
                                    soc_matrix_rs(alpha, 1)%matrix)
         END DO
         CALL dbcsr_deallocate_matrix_set(soc_antisymmetric)
      ELSE
         soc_matrix_rs => soc_antisymmetric
      END IF

   END SUBROUTINE screened_spin_orbit_matrices

! **************************************************************************************************
!> \brief Charge Q(l) that screens the nucleus of charge Z in the spin-orbit matrix elements of
!>        atomic orbitals of angular momentum l: Q(l) = 0, 2, 10, 28 for l = 0, ..., 3 (J. C.
!>        Boettger, Phys. Rev. B 62, 7809 (2000)). Chosen in this module: Q(4) = 60, Q(5) = 110
!>        (continuing the electron counts of closed shells), Q(5) for l > 5, and, if Z ≤ Q(l),
!>        Q(l') of the largest l' < l with Z > Q(l'), so that 0 ≤ Q/Z < 1.
!> \param z nuclear charge Z
!> \param l angular momentum l
!> \return Q(l)
! **************************************************************************************************
   PURE FUNCTION screening_charge(z, l) RESULT(q)
      REAL(KIND=dp), INTENT(IN)                          :: z
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp)                                      :: q

      REAL(KIND=dp), DIMENSION(0:5), PARAMETER :: &
         q_of_l = [0.0_dp, 2.0_dp, 10.0_dp, 28.0_dp, 60.0_dp, 110.0_dp]

      INTEGER                                            :: lq

      lq = MIN(l, 5)
      DO WHILE (lq > 0 .AND. z <= q_of_l(lq))
         lq = lq - 1
      END DO
      q = q_of_l(lq)

   END FUNCTION screening_charge

END MODULE x2c_relativistic_hamiltonian
