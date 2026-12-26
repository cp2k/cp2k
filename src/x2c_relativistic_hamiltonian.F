!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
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
!>        With k-points, all matrices carry a k-point k (Bloch sums over cells R) and Δh_pq(k) is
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
!>        constant shift of V does not change Δh, and the smooth part Z erf(α r)/r is nearly
!>        constant where the relativistic correction is large (close to the nuclei).
!>
!>        Parallelisation: the matrices of the primitive Gaussians in real space are DBCSR matrices
!>        with one block per atom and exponent range of the χ_p; pairs of blocks without overlap are
!>        not stored (steep functions of different atoms). The decoupling uses full matrices: at the
!>        Γ point distributed over all MPI ranks; with k-points, S(k), T(k), V(k), W(k) come from
!>        Bloch sums in k-point groups that are as small as the memory allows, and for the energy
!>        every k-point is then decoupled with LAPACK on one MPI rank of its group (forces:
!>        one k-point at a time in each group).
!> \par History
!>      12.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE x2c_relativistic_hamiltonian
   USE ai_contraction,                  ONLY: ab_contract,&
                                              decontraction
   USE ai_kinetic,                      ONLY: kinetic
   USE ai_overlap,                      ONLY: overlap_ab
   USE ai_overlap3,                     ONLY: overlap3
   USE ai_verfc,                        ONLY: verfc
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: allocate_gto_basis_set,&
                                              create_primitive_basis_set,&
                                              deallocate_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_gemm,&
                                              cp_cfm_hermitian_part,&
                                              cp_cfm_lu_invert,&
                                              cp_cfm_scale,&
                                              cp_cfm_scale_and_add,&
                                              cp_cfm_transpose
   USE cp_cfm_diag,                     ONLY: cp_cfm_geeig,&
                                              cp_cfm_heevd,&
                                              cp_cfm_power
   USE cp_cfm_types,                    ONLY: &
        cp_cfm_create, cp_cfm_get_info, cp_cfm_release, cp_cfm_set_all, cp_cfm_to_cfm, &
        cp_cfm_to_cfm_submat_general, cp_cfm_to_fm, cp_cfm_type, cp_fm_to_cfm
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
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_get,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE external_potential_types,        ONLY: all_potential_type,&
                                              get_potential
   USE input_constants,                 ONLY: rskp_backend_fft,&
                                              rskp_backend_gemm,&
                                              soc_method_x2c
   USE input_section_types,             ONLY: section_vals_val_get
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_methods,                  ONLY: kpoint_density_transform,&
                                              kpoint_env_initialize,&
                                              kpoint_init_cell_index,&
                                              kpoint_initialize,&
                                              kpoint_initialize_mos
   USE kpoint_transform,                ONLY: rskp_prepared_transform_type,&
                                              rskp_transform_evaluate,&
                                              rskp_transform_prepare,&
                                              rskp_transform_release
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_env_type,&
                                              kpoint_release,&
                                              kpoint_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: pi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: diag_complex,&
                                              diamat_all
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB,&
                                              mp_para_env_type
   USE orbital_pointers,                ONLY: coset,&
                                              init_orbital_pointers,&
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
   USE qs_mo_types,                     ONLY: allocate_mo_set,&
                                              deallocate_mo_set,&
                                              mo_set_type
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
   USE ri_rs_memory_budget,             ONLY: budget_after_reserve,&
                                              bytes_per_GB,&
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

   ! memory in bytes per MPI rank for the full matrices of one X2C decoupling; sets the size of the
   ! k-point groups of the decoupling
   REAL(KIND=dp), PARAMETER, PRIVATE    :: decoupling_memory_per_rank = 5.0E8_dp

   ! complex n x n matrices (n primitive Gaussians in the cell) in memory for one k-point decoupled
   ! with LAPACK, at its peak (in the diagonalisation of the 2n x 2n modified Dirac equation):
   ! S, T, V, W (4), Δh_μν (1, counted as n x n), X and V' (2), the 2n x 2n matrix and its
   ! eigenvectors (8), work arrays of ZHEEVD (8)
   INTEGER, PARAMETER, PRIVATE          :: n_matrices_per_kpoint = 23

   ! operators sent to the MPI rank that decouples a k-point: S, T, V, W
   INTEGER, PARAMETER, PRIVATE          :: n_operators = 4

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

   ! in the crystal, combinations of the primitive Gaussians at one k-point with an overlap
   ! eigenvalue below this fraction of the largest one are left out (canonical orthogonalisation);
   ! V(k) and W(k) of the remaining combinations are accurate enough for the decoupling
   ! (1e-10 gave positive eigenvalues of W(k) and a spurious solution, AlSb)
   REAL(KIND=dp), PARAMETER, PRIVATE    :: overlap_eigenvalue_threshold = 1.0E-8_dp

   ! of these, combinations with a kinetic energy below this fraction of the largest one (Bloch sums
   ! of diffuse functions close to a constant function at Γ) have no small component σ·p χ and
   ! make the metric of the modified Dirac equation singular; they are left out as well
   REAL(KIND=dp), PARAMETER, PRIVATE    :: kinetic_eigenvalue_threshold = 1.0E-12_dp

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
   ! for forces, the density matrix P̃
   INTEGER, PARAMETER, PRIVATE          :: n_primitive_matrices = 5, darwin_row = 5, &
                                           density_row = 6

   ! factors of the element-wise products in the derivatives of the decoupling
   INTEGER, PARAMETER, PRIVATE          :: kernel_sqrt = 1, kernel_inverse_sqrt = 2, &
                                           kernel_inverse_energy_gap = 3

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
                                                            correction_in_atomic_orbitals, &
                                                            spin_orbit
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
      ! k-points, energy only: Δh(k) is contracted to the atomic orbitals at every k-point
      correction_in_atomic_orbitals = dft_control%nimages > 1 .AND. .NOT. calculate_forces .AND. &
                                      .NOT. spin_orbit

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

      ! 3. k-mesh of the decoupling, N_i = 2 max|R_i| + 1, k and -k counted once; a k-point
      !    group holds S, T, V, W (with forces also P̃) of all cells R and about 40 (72) complex
      !    matrices of one k-point, and Δh_μν(k) in the atomic orbitals (with forces Δh_pq(k),
      !    Ḡ^S(k), Ḡ^T(k), Ḡ^V(k), Ḡ^W(k) in the primitive Gaussians) of every k-point of the
      !    group; with the spin-orbit matrices S, T, V, W, W^x, W^y, W^z of all cells R, about 54
      !    complex matrices of one k-point, and Δh(k), L̃^x(k), L̃^y(k), L̃^z(k) of every k-point of
      !    the group; Γ point only: k = 0, cells R summed in one matrix
      !
      NULLIFY (x2c_kpoints)
      nimg_prim = 1
      IF (dft_control%nimages > 1) THEN
         IF (calculate_forces) THEN
            CALL create_x2c_kpoints(qs_env, sab_nl, sab_x2c, block_size, 5, 72, 5, .FALSE., &
                                    x2c_kpoints, nimg_prim)
         ELSE IF (spin_orbit) THEN
            CALL create_x2c_kpoints(qs_env, sab_nl, sab_x2c, block_size, 7, 54, 4, .FALSE., &
                                    x2c_kpoints, nimg_prim)
         ELSE
            CALL create_x2c_kpoints(qs_env, sab_nl, sab_x2c, block_size, 4, 40, 1, .TRUE., &
                                    x2c_kpoints, nimg_prim)
         END IF
      END IF

      ! 4. S_pq(R), T_pq(R), V_pq(R) and W_pq(R) = <∇χ_p|V|∇χ_q(R)> of the primitive Gaussians,
      !    V = Σ_A -Z_A erfc(α |r - R_A|)/|r - R_A| (screened nuclei), and the Darwin term of the
      !    smooth nuclear charges Z_A erf(α |r - R_A|)/|r - R_A| left out of V,
      !
      !      D_pq(R) = π/(2c^2) Σ_A Z_A (α^2/π)^(3/2) <χ_p|exp(-α^2 |r - R_A|^2)|χ_q(R)>,
      !
      !    with forces also the density matrix in the primitive Gaussians,
      !
      !      P̃_pq(R) = Σ_μν C_pμ P_μν(R) C_qν,
      !
      !    for the spin-orbit matrices also, with the same integrals of V,
      !
      !      W^α_pq(R) = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q(R)>,   W^α_qp(-R) = -W^α_pq(R)
      !
      IF (calculate_forces) THEN
         CALL create_x2c_matrices(block_dist, block_size, sab_x2c, x2c_kpoints, density_row, &
                                  nimg_prim, primitive_rs)
      ELSE
         CALL create_x2c_matrices(block_dist, block_size, sab_x2c, x2c_kpoints, &
                                  n_primitive_matrices, nimg_prim, primitive_rs)
      END IF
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

      ! 5. modified Dirac equation at every k-point k of the mesh,
      !
      !      Δh_pq(k) = [h^X2C(k) - T(k) - V(k)]_pq,
      !      Δh_pq(R) = Σ_k w_k e^(-ik·R) Δh_pq(k),
      !
      !    with forces also the derivatives of E(k) = Re Tr[P̃(k) Δh(k)] with respect to
      !    M = S, T, V, W,
      !
      !      Ḡ^M_pq(R) = Σ_k w_k e^(-ik·R) ∂E(k)/∂M_qp(k),
      !
      !    for the spin-orbit matrices also, with B(k) = C_S(k) A^†(k) of the decoupling,
      !
      !      L̃^α_pq(k) = -[B^†(k) W^α(k) B(k)]_pq/(4c^2),
      !      L̃^α_pq(R) = Σ_k w_k e^(-ik·R) L̃^α_pq(k).
      !
      !    L̃^α_qp(-R) = -L̃^α_pq(R): spin_orbit_rs holds the blocks a ≤ b only, in DBCSR matrices
      !    of symmetric type, and only these blocks are read in step 8
      !
      IF (correction_in_atomic_orbitals) THEN
         CALL dbcsr_get_info(matrix_t(1)%matrix, row_blk_size=ao_size)
         CALL create_x2c_matrices(dbcsr_dist, ao_size, sab_nl, x2c_kpoints, 1, nimg_prim, &
                                  correction_rs)
      ELSE
         CALL create_x2c_matrices(block_dist, block_size, sab_x2c, x2c_kpoints, 1, nimg_prim, &
                                  correction_rs)
      END IF
      IF (calculate_forces) THEN
         CALL create_x2c_matrices(block_dist, block_size, sab_x2c, x2c_kpoints, &
                                  n_primitive_matrices, nimg_prim, adjoint_rs)
         IF (dft_control%nimages == 1) THEN
            CALL x2c_correction_gamma(qs_env, primitive_rs, correction_rs, adjoint_rs)
         ELSE
            CALL x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, sab_x2c, primitive_rs, &
                                        correction_rs, adjoint_rs)
         END IF
      ELSE IF (spin_orbit) THEN
         CALL create_x2c_matrices(block_dist, block_size, sab_x2c, x2c_kpoints, 3, nimg_prim, &
                                  spin_orbit_rs)
         IF (dft_control%nimages == 1) THEN
            CALL x2c_correction_gamma(qs_env, primitive_rs, correction_rs, w_so_rs=w_so_rs, &
                                      spin_orbit_rs=spin_orbit_rs)
         ELSE
            CALL x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, sab_x2c, primitive_rs, &
                                        correction_rs, w_so_rs=w_so_rs, &
                                        spin_orbit_rs=spin_orbit_rs)
         END IF
      ELSE
         IF (dft_control%nimages == 1) THEN
            CALL x2c_correction_gamma(qs_env, primitive_rs, correction_rs)
         ELSE
            CALL x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, sab_x2c, primitive_rs, &
                                        correction_rs, block_atom=block_atom, &
                                        block_kind=block_kind, contraction=contraction)
         END IF
      END IF

      ! 6. T_μν(R) += Σ_pq C_pμ [Δh_pq(R) + D_pq(R)] C_qν; k-points, energy only: Δh_μν(R) from
      !    Δh_μν(k) = Σ_pq C_pμ Δh_pq(k) C_qν
      !
      CALL add_x2c_matrix_to_scf_cells(qs_env, x2c_kpoints, nimg_prim, &
                                       primitive_rs(darwin_row, :), matrix_t, block_atom, &
                                       block_kind, contraction)
      IF (correction_in_atomic_orbitals) THEN
         CALL add_x2c_matrix_to_scf_cells(qs_env, x2c_kpoints, nimg_prim, correction_rs(1, :), &
                                          matrix_t)
      ELSE
         CALL add_x2c_matrix_to_scf_cells(qs_env, x2c_kpoints, nimg_prim, correction_rs(1, :), &
                                          matrix_t, block_atom, block_kind, contraction)
      END IF

      ! 7. forces dE/dR_A = Σ_R Σ_pq Σ_M Ḡ^M_pq(R) ∂M_pq(R)/∂R_A, M = S, T, V, W, D, and virial
      !
      IF (calculate_forces) THEN
         CALL x2c_forces_and_virial(qs_env, range_basis, block_atom, block_kind, x2c_kpoints, &
                                    nimg_prim, sab_x2c, primitive_rs, adjoint_rs)
         CALL dbcsr_deallocate_matrix_set(adjoint_rs)
      END IF

      ! 8. spin-orbit matrices in the atomic orbitals with the screened-nuclear-spin-orbit factor
      !    f_μν for the two-electron spin-orbit terms,
      !
      !      L^α_μν(R) = f_μν Σ_pq C_pμ L̃^α_pq(R) C_qν
      !
      IF (spin_orbit) THEN
         CALL spin_orbit_matrices_in_atomic_orbitals(qs_env, x2c_kpoints, nimg_prim, block_atom, &
                                                     block_kind, contraction, spin_orbit_rs, &
                                                     matrix_t(1)%matrix, sab_nl, &
                                                     rel_control%x2c_spin_orbit_matrices)
         CALL dbcsr_deallocate_matrix_set(w_so_rs)
         CALL dbcsr_deallocate_matrix_set(spin_orbit_rs)
      END IF

      CALL dbcsr_deallocate_matrix_set(primitive_rs)
      CALL dbcsr_deallocate_matrix_set(correction_rs)
      IF (ASSOCIATED(x2c_kpoints)) CALL kpoint_release(x2c_kpoints)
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
!> \brief K-points of the X2C decoupling: Monkhorst-Pack mesh N_i = 2 max|R_i| + 1 (it covers all
!>        cells R of the neighbor list exactly once, transforms R <-> k by FFT) and one full matrix
!>        of the primitive Gaussians per group-local k-point. S, T, V, W(R) are real, so
!>        Δh(-k) = Δh(k)^*, and of k and -k only one is kept with twice the weight (time reversal,
!>        no other symmetry). The k-point groups are as small as the memory allows, so that the
!>        many small eigenvalue problems run in parallel and the time drops with the number of
!>        nodes. Every group holds a copy of S, T, V, W of all cells R (n_R elements each, both
!>        triangles) and about 40 complex n x n
!>        matrices for the decoupling (n primitive Gaussians in the cell); with forces also P̃ in
!>        all cells R and about 72 complex n x n matrices. Per MPI rank this is at most
!>        decoupling_memory_per_rank bytes. The results Δh(k) (with forces also Ḡ^M(k)) of all
!>        k-points of a group are kept until the transform k -> R; per MPI rank they take N_k n_kp
!>        16 n^2/N_ranks bytes whatever the group size, with forces printed with the memory of the
!>        decoupling.
!>        Energy only: n_matrices_per_kpoint complex n x n matrices for every k-point that an MPI
!>        rank decouples at the same time, printed by x2c_correction_kpoints_lapack.
!> \param qs_env ...
!> \param sab_nl ...
!> \param sab_x2c neighbor list of the blocks of the primitive Gaussians
!> \param block_size number of primitive Gaussians of every block
!> \param n_matrices_rs number of real matrices in all cells R that every k-point group holds
!> \param n_matrices_k number of complex n x n matrices that every k-point group holds
!> \param n_matrices_kp number of complex n x n matrices kept for every k-point
!> \param correction_in_atomic_orbitals the matrices kept for every k-point (kp_env(:)%cpmat) are
!>        matrices of the atomic orbitals, not of the primitive Gaussians
!> \param x2c_kpoints k-points of the decoupling
!> \param nimg number of cells R of the neighbor list
! **************************************************************************************************
   SUBROUTINE create_x2c_kpoints(qs_env, sab_nl, sab_x2c, block_size, n_matrices_rs, &
                                 n_matrices_k, n_matrices_kp, correction_in_atomic_orbitals, &
                                 x2c_kpoints, nimg)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl, sab_x2c
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: block_size
      INTEGER, INTENT(IN)                                :: n_matrices_rs, n_matrices_k, &
                                                            n_matrices_kp
      LOGICAL, INTENT(IN)                                :: correction_in_atomic_orbitals
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(OUT)                               :: nimg

      INTEGER                                            :: group_size, iblock, ikp, jblock, n_kp, &
                                                            npe, nprim, unit_nr
      INTEGER, DIMENSION(3)                              :: cell, max_cell
      REAL(KIND=dp)                                      :: memory_kp, memory_per_group, &
                                                            n_elements_rs
      TYPE(cell_type), POINTER                           :: cell_ptr
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(mo_set_type), DIMENSION(1)                    :: mos_prim
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, particle_set=particle_set, cell=cell_ptr, para_env=para_env, &
                      blacs_env=blacs_env, qs_kind_set=qs_kind_set)

      ! largest cell R of the neighbor list and number of matrix elements n_R of all block pairs
      ! (a, b, R)
      max_cell(:) = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, cell=cell)
         max_cell(:) = MAX(max_cell(:), ABS(cell(:)))
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)
      n_elements_rs = 0.0_dp
      CALL neighbor_list_iterator_create(nl_iterator, sab_x2c)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iblock, jatom=jblock)
         n_elements_rs = n_elements_rs + 2.0_dp*REAL(block_size(iblock), dp)* &
                         REAL(block_size(jblock), dp)
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)
      CALL para_env%max(max_cell)
      CALL para_env%sum(n_elements_rs)

      CALL kpoint_create(x2c_kpoints)
      x2c_kpoints%kp_scheme = "MONKHORST-PACK"
      x2c_kpoints%nkp_grid(:) = 2*max_cell(:) + 1
      x2c_kpoints%full_grid = .FALSE.
      ! k -> R transform by FFT (by GEMM it holds every block of all cells R on every MPI rank,
      ! ZnO 4x4x4: 955 instead of 277 GB per node); R -> k by GEMM, one k-point at a time (the
      ! FFT keeps S(k), T(k), V(k), W(k) of all k-points)
      x2c_kpoints%rskp_transform = rskp_backend_fft
      CALL kpoint_initialize(x2c_kpoints, particle_set, cell_ptr)

      nprim = SUM(block_size)
      ! size of the matrices kept for every k-point
      n_kp = nprim
      IF (correction_in_atomic_orbitals) CALL get_qs_kind_set(qs_kind_set, nsgf=n_kp)

      ! smallest k-point group that divides the MPI ranks, gives every group at least one k-point
      ! and keeps the memory per rank, n_matrices_rs n_R real and n_matrices_k n^2 complex numbers
      ! per group, below decoupling_memory_per_rank
      npe = para_env%num_pe
      memory_per_group = REAL(n_matrices_rs, dp)*8.0_dp*n_elements_rs + &
                         REAL(n_matrices_k, dp)*16.0_dp*REAL(nprim, dp)**2
      DO group_size = 1, npe
         IF (MOD(npe, group_size) /= 0) CYCLE
         IF (npe/group_size > x2c_kpoints%nkp) CYCLE
         IF (memory_per_group/REAL(group_size, dp) <= decoupling_memory_per_rank) EXIT
      END DO
      x2c_kpoints%parallel_group_size = MIN(group_size, npe)
      CALL kpoint_env_initialize(x2c_kpoints, para_env, blacs_env)
      memory_kp = REAL(x2c_kpoints%nkp, dp)*REAL(n_matrices_kp, dp)*16.0_dp*REAL(n_kp, dp)**2/ &
                  REAL(npe, dp)
      unit_nr = cp_logger_get_default_io_unit()
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T71,I10)') "X2C| Number of k-points of the decoupling", &
            x2c_kpoints%nkp, "X2C| MPI ranks per k-point group of the decoupling", &
            x2c_kpoints%parallel_group_size
         ! energy only: x2c_correction_kpoints_lapack prints the memory
         IF (.NOT. correction_in_atomic_orbitals) THEN
            WRITE (unit_nr, '(T3,A,T71,F10.1)') "X2C| Memory of the decoupling per MPI rank [GB]", &
               1.0E-9_dp*(memory_per_group/REAL(x2c_kpoints%parallel_group_size, dp) + memory_kp)
         END IF
      END IF

      ! complex n_kp x n_kp matrices in the k-point groups (kp_env(:)%cpmat); the energy-weighted
      ! density matrices kp_env(:)%cwmat are not used
      CALL allocate_mo_set(mos_prim(1), nao=n_kp, nmo=1, nelectron=0, n_el_f=0.0_dp, &
                           maxocc=1.0_dp, flexible_electron_count=0.0_dp)
      CALL kpoint_initialize_mos(x2c_kpoints, mos_prim)
      CALL deallocate_mo_set(mos_prim(1))
      DO ikp = 1, x2c_kpoints%kp_range(2) - x2c_kpoints%kp_range(1) + 1
         CALL cp_cfm_release(x2c_kpoints%kp_env(ikp)%cwmat(1))
         DEALLOCATE (x2c_kpoints%kp_env(ikp)%cwmat)
      END DO

      CALL kpoint_init_cell_index(x2c_kpoints, sab_nl, para_env, nimg)

   END SUBROUTINE create_x2c_kpoints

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
         imy_first, ipair_cell, irow, iset, jblock, jmg, jset, katom, kkind, last_pair, ldai, &
         maxco, maxl, mepos, nblock, ncoa, ncob, nkind, nmatrix, nmy_pair_cell, npair_cell, nsa, &
         nsb, nsgf_max, nspin_orbit, nthread, owner, pos_int
      INTEGER(KIND=int_8)                                :: numbers_in_round, numbers_of_pair, &
                                                            pos_real
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: my_pos_real, numbers_for_owner, &
                                                            owner_pos_real
      INTEGER, ALLOCATABLE, DIMENSION(:) :: count_block, my_owner, my_pos_block, my_pos_int, &
         recv_count_int, recv_count_real, recv_displ_int, recv_displ_real, recv_int, &
         send_count_int, send_count_real, send_displ_int, send_displ_real, send_int
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: pair_blocks_cell
      INTEGER, DIMENSION(:), POINTER                     :: block_size
      LOGICAL                                            :: found, found_minus_r
      REAL(KIND=dp)                                      :: background, c2, dab, dac, dbc, &
                                                            transpose_sign
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ff, nucleus_radius, recv_real, &
                                                            round_real, send_real, zeff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dar, kab, pab, pair_rab, pvp_work, sab, &
                                                            vab, vnab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: pair_block, sabc, verf, vnuc, wab
      REAL(KIND=dp), DIMENSION(3)                        :: rab, rac, rbc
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
      ! W = <∇χ_p|V|∇χ_q> needs angular momenta up to l + 1
      CALL init_orbital_pointers(maxl + 2)
      ldai = ncoset(maxl + 1)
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
!$OMP        nkind, block_atom, block_kind, nucleus_iterator, nucleus_radius, zeff, c2, maxl, &
!$OMP        maxco, nsgf_max, ldai, ncoset, x2c_kpoints, my_pos_int, my_pos_real, send_int, &
!$OMP        send_real, nspin_orbit, nmatrix) &
!$OMP PRIVATE(imy, ipair_cell, iblock, jblock, iatom, ikind, rab, basis_a, basis_b, dab, iset, &
!$OMP         jset, ncoa, ncob, kkind, katom, rac, dac, rbc, dbc, nsa, nsb, img, irow, icol, &
!$OMP         imatrix, alpha, pos_int, pos_real, mepos, sab, kab, vab, vnab, pab, dar, sabc, &
!$OMP         pvp_work, verf, vnuc, ff, pair_block, wab)
      mepos = 0
!$    mepos = omp_get_thread_num()
      ! Cartesian integrals of one pair of sets, spherical block of the block pair
      ALLOCATE (sab(maxco, maxco), kab(maxco, maxco), vab(maxco, maxco), vnab(maxco, maxco), &
                pab(maxco, maxco), dar(maxco, maxco), sabc(maxco, maxco, 1), &
                pvp_work(ncoset(maxl), ncoset(maxl)), verf(ldai, ldai, 2*maxl + 3), &
                vnuc(ldai, ldai, 2*maxl + 3), ff(0:2*maxl + 3), &
                pair_block(nsgf_max, nsgf_max, nmatrix))
      ! not allocated without w_so_rs: verfc then treats pVxp_sum as absent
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
         dab = NORM2(rab)

         ! S, T, V, W and D of one pair of sets, V and W of all screened nuclei C, then to the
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
               vab(1:ncoa, 1:ncob) = 0.0_dp
               vnab(1:ncoa, 1:ncob) = 0.0_dp
               pab(1:ncoa, 1:ncob) = 0.0_dp
               dar(1:ncoa, 1:ncob) = 0.0_dp
               IF (nspin_orbit > 0) wab(1:ncoa, 1:ncob, :) = 0.0_dp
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

               DO kkind = 1, nkind
                  CALL nl_set_sub_iterator(nucleus_iterator, ikind, kkind, iatom, mepos=mepos)
                  DO WHILE (nl_sub_iterate(nucleus_iterator, mepos=mepos) == 0)
                     CALL get_iterator_info(nucleus_iterator, jatom=katom, r=rac, mepos=mepos)
                     dac = NORM2(rac)
                     rbc(:) = rac(:) - rab(:)
                     dbc = NORM2(rbc)
                     CALL verfc(basis_a%lmax(iset), basis_a%npgf(iset), basis_a%zet(:, iset), &
                                basis_a%pgf_radius(:, iset), basis_a%lmin(iset), &
                                basis_b%lmax(jset), basis_b%npgf(jset), basis_b%zet(:, jset), &
                                basis_b%pgf_radius(:, jset), basis_b%lmin(jset), &
                                screening_exponent, nucleus_radius(kkind), zeff(kkind), &
                                zeff(kkind)*(screening_exponent/pi)**1.5_dp, &
                                rab, dab**2, rac, dac**2, dbc**2, vab, verf, vnuc, ff, &
                                vnabc=vnab, pVp_sum=pab, pVp=pvp_work, dkh_erfc=.TRUE., &
                                pVxp_sum=wab)
                     ! overlap3 leaves the rows and columns of l < l_min untouched
                     sabc(1:ncoa, 1:ncob, 1) = 0.0_dp
                     CALL overlap3(basis_a%lmax(iset), basis_a%npgf(iset), basis_a%zet(:, iset), &
                                   basis_a%pgf_radius(:, iset), basis_a%lmin(iset), &
                                   basis_b%lmax(jset), basis_b%npgf(jset), basis_b%zet(:, jset), &
                                   basis_b%pgf_radius(:, jset), basis_b%lmin(jset), &
                                   0, 1, [screening_exponent], [nucleus_radius(kkind)], 0, &
                                   rab, dab, rac, dac, rbc, dbc, sabc)
                     dar(1:ncoa, 1:ncob) = dar(1:ncoa, 1:ncob) + &
                                           pi/(2.0_dp*c2)*zeff(kkind)* &
                                           (screening_exponent/pi)**1.5_dp*sabc(1:ncoa, 1:ncob, 1)
                  END DO
               END DO

               vab(1:ncoa, 1:ncob) = vab(1:ncoa, 1:ncob) + vnab(1:ncoa, 1:ncob)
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
      DEALLOCATE (sab, kab, vab, vnab, pab, dar, sabc, pvp_work, verf, vnuc, ff, pair_block)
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
!>        otherwise all Cartesian functions up to lmax (verfc)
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
!> \brief Γ point: Δh_pq = [h^X2C - T - V]_pq of the matrices summed over all cells R, full
!>        matrices distributed over all MPI ranks; forces: Ḡ^M_pq of M = S, T, V, W; spin-orbit
!>        matrices: L̃^α_pq = -[B^† W^α B]_pq/(4c^2).
!> \param qs_env ...
!> \param primitive_rs S, T, V, W (and P̃ for forces) of the primitive Gaussians (one image)
!> \param correction_rs Δh_pq (one image)
!> \param adjoint_rs Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W (one image), for forces
!> \param w_so_rs W^α_pq = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q> (α, one image), antisymmetric
!> \param spin_orbit_rs L̃^α_pq (α, one image), only the blocks of atoms A ≤ B; not with forces
! **************************************************************************************************
   SUBROUTINE x2c_correction_gamma(qs_env, primitive_rs, correction_rs, adjoint_rs, w_so_rs, &
                                   spin_orbit_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs, correction_rs
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: adjoint_rs, w_so_rs, spin_orbit_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_gamma'

      INTEGER                                            :: alpha, handle, imatrix, nprim
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type)                                  :: correction_k, density_k
      TYPE(cp_cfm_type), DIMENSION(3)                    :: spin_orbit_k, w_so_k
      TYPE(cp_cfm_type), DIMENSION(4)                    :: adjoint_k, operator_k
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: fm_work
      TYPE(dbcsr_type)                                   :: matrix_nosym
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)
      CALL dbcsr_get_info(primitive_rs(1, 1)%matrix, nfullrows_total=nprim)
      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, para_env=para_env, context=blacs_env, nrow_global=nprim, &
                               ncol_global=nprim)
      CALL cp_fm_create(fm_work, fm_struct)
      CALL cp_cfm_create(correction_k, fm_struct)
      CALL dbcsr_create(matrix_nosym, template=primitive_rs(1, 1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      ! S, T, V, W
      DO imatrix = 1, 4
         CALL cp_cfm_create(operator_k(imatrix), fm_struct)
         CALL dbcsr_desymmetrize(primitive_rs(imatrix, 1)%matrix, matrix_nosym)
         CALL copy_dbcsr_to_fm(matrix_nosym, fm_work)
         CALL cp_fm_to_cfm(msourcer=fm_work, mtarget=operator_k(imatrix))
      END DO

      CPASSERT(.NOT. (PRESENT(adjoint_rs) .AND. PRESENT(spin_orbit_rs)))
      IF (PRESENT(adjoint_rs)) THEN
         ! P̃
         CALL cp_cfm_create(density_k, fm_struct)
         CALL dbcsr_desymmetrize(primitive_rs(density_row, 1)%matrix, matrix_nosym)
         CALL copy_dbcsr_to_fm(matrix_nosym, fm_work)
         CALL cp_fm_to_cfm(msourcer=fm_work, mtarget=density_k)
         DO imatrix = 1, 4
            CALL cp_cfm_create(adjoint_k(imatrix), fm_struct)
         END DO
         CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                  correction_k, density_k, adjoint_k)
         DO imatrix = 1, 4
            CALL cp_cfm_to_fm(adjoint_k(imatrix), mtargetr=fm_work)
            CALL copy_fm_to_dbcsr(fm_work, adjoint_rs(imatrix, 1)%matrix, keep_sparsity=.TRUE.)
            CALL cp_cfm_release(adjoint_k(imatrix))
         END DO
         CALL cp_cfm_release(density_k)
      ELSE IF (PRESENT(spin_orbit_rs)) THEN
         DO alpha = 1, 3
            CALL cp_cfm_create(w_so_k(alpha), fm_struct)
            CALL cp_cfm_create(spin_orbit_k(alpha), fm_struct)
            CALL dbcsr_desymmetrize(w_so_rs(alpha, 1)%matrix, matrix_nosym)
            CALL copy_dbcsr_to_fm(matrix_nosym, fm_work)
            CALL cp_fm_to_cfm(msourcer=fm_work, mtarget=w_so_k(alpha))
         END DO
         CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                  correction_k, w_so=w_so_k, spin_orbit=spin_orbit_k)
         ! L̃^α is real at the Γ point
         DO alpha = 1, 3
            CALL cp_cfm_to_fm(spin_orbit_k(alpha), mtargetr=fm_work)
            CALL copy_fm_to_dbcsr(fm_work, spin_orbit_rs(alpha, 1)%matrix, keep_sparsity=.TRUE.)
            CALL cp_cfm_release(w_so_k(alpha))
            CALL cp_cfm_release(spin_orbit_k(alpha))
         END DO
      ELSE
         CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                  correction_k)
      END IF

      CALL cp_cfm_to_fm(correction_k, mtargetr=fm_work)
      CALL copy_fm_to_dbcsr(fm_work, correction_rs(1, 1)%matrix, keep_sparsity=.TRUE.)

      DO imatrix = 1, 4
         CALL cp_cfm_release(operator_k(imatrix))
      END DO
      CALL cp_cfm_release(correction_k)
      CALL cp_fm_release(fm_work)
      CALL cp_fm_struct_release(fm_struct)
      CALL dbcsr_release(matrix_nosym)

      CALL timestop(handle)

   END SUBROUTINE x2c_correction_gamma

! **************************************************************************************************
!> \brief K-points: Δh_pq(k) = [h^X2C(k) - T(k) - V(k)]_pq at every k-point of the X2C mesh in its
!>        k-point group, then Δh_pq(R) = Σ_k w_k e^(-ik·R) Δh_pq(k); forces: the same for Ḡ^M of
!>        M = S, T, V, W, with P̃_pq(k) = Σ_R e^(ik·R) P̃_pq(R); spin-orbit matrices: the same for
!>        L̃^α_pq(k) = -[B^†(k) W^α(k) B(k)]_pq/(4c^2), with W^α_qp(-R) = -W^α_pq(R).
!> \param qs_env ...
!> \param x2c_kpoints ...
!> \param sab_nl neighbor list of the atomic orbitals
!> \param sab_x2c neighbor list of the blocks of the primitive Gaussians
!> \param primitive_rs S, T, V, W (and P̃ for forces) of the primitive Gaussians for every cell R;
!>        energy only: S, T, V, W are cleared once their Bloch sums are prepared
!> \param correction_rs Δh_pq(R); energy only: Δh_μν(R) of the atomic orbitals
!> \param adjoint_rs Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W for every cell R, for forces
!> \param w_so_rs W^α_pq(R) = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q(R)> (α, cell R), antisymmetric
!> \param spin_orbit_rs L̃^α_pq(R) (α, cell R), only the blocks a ≤ b, L̃^α_qp(-R) = -L̃^α_pq(R);
!>        not with forces
!> \param block_atom atom of every block; energy only
!> \param block_kind block kind of every block; energy only
!> \param contraction C_pμ of every block kind; energy only, Δh_μν(k) = Σ_pq C_pμ Δh_pq(k) C_qν
! **************************************************************************************************
   SUBROUTINE x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, sab_x2c, primitive_rs, &
                                     correction_rs, adjoint_rs, w_so_rs, spin_orbit_rs, &
                                     block_atom, block_kind, contraction)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl, sab_x2c
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs, correction_rs
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: adjoint_rs, w_so_rs, spin_orbit_rs
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: block_atom, block_kind
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: contraction

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_kpoints'
      INTEGER, DIMENSION(5), PARAMETER :: operator_rows = [1, 2, 3, 4, density_row]

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: contraction_cell
      INTEGER                                            :: alpha, handle, iatom, iblock, ik, ikp, &
                                                            imatrix, img, kplocal, n_kp, nblock, &
                                                            nmatrix, nprim, unit_nr
      INTEGER, DIMENSION(:), POINTER                     :: kp_offset, kp_size, prim_offset, &
                                                            prim_size
      REAL(KIND=dp)                                      :: t1
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type), ALLOCATABLE                     :: response_kp(:, :)
      TYPE(cp_cfm_type), DIMENSION(3)                    :: w_so_k
      TYPE(cp_cfm_type), DIMENSION(5)                    :: operator_k
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct, fm_struct_all
      TYPE(cp_fm_type), DIMENSION(2)                     :: fmwork
      TYPE(dbcsr_p_type), POINTER                        :: response_rs(:, :)
      TYPE(dbcsr_type), POINTER                          :: tempmat
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: correction_nl
      TYPE(rskp_prepared_transform_type)                 :: transform, transform_so

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)
      unit_nr = cp_logger_get_default_io_unit()
      kplocal = x2c_kpoints%kp_range(2) - x2c_kpoints%kp_range(1) + 1
      CPASSERT(.NOT. (PRESENT(adjoint_rs) .AND. PRESENT(spin_orbit_rs)))
      CALL dbcsr_get_info(primitive_rs(1, 1)%matrix, nfullrows_total=nprim, &
                          nblkrows_total=nblock, row_blk_size=prim_size, &
                          row_blk_offset=prim_offset)
      CALL dbcsr_get_info(correction_rs(1, 1)%matrix, nfullrows_total=n_kp, &
                          row_blk_size=kp_size, row_blk_offset=kp_offset)
      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, para_env=x2c_kpoints%para_env_kp, &
                               context=x2c_kpoints%blacs_env, nrow_global=nprim, &
                               ncol_global=nprim)

      ! S_pq(k), T_pq(k), V_pq(k), W_pq(k) = Σ_R e^(ik·R) X_pq(R) in the k-point groups; forces:
      ! also P̃_pq(k), and Ḡ^M_pq(k) of M = S, T, V, W is kept for every k-point of the group
      nmatrix = 4
      IF (PRESENT(adjoint_rs)) THEN
         nmatrix = 5
         response_rs => adjoint_rs
         ALLOCATE (response_kp(kplocal, 4))
      END IF
      CALL rskp_transform_prepare(transform, primitive_rs, operator_rows(1:nmatrix), sab_x2c, &
                                  x2c_kpoints%cell_to_index, fm_struct, para_env, &
                                  x2c_kpoints%para_env_kp, x2c_kpoints%para_env_inter_kp, &
                                  rskp_backend_gemm, &
                                  x2c_kpoints%xkp, x2c_kpoints%nkp_grid, x2c_kpoints%kp_dist)
      DO imatrix = 1, nmatrix
         CALL cp_cfm_create(operator_k(imatrix), fm_struct)
      END DO

      ! spin-orbit matrices: W^α_pq(k) from the stored blocks and minus their transposes, and
      ! L̃^α_pq(k) kept for every k-point of the group
      IF (PRESENT(spin_orbit_rs)) THEN
         CALL rskp_transform_prepare(transform_so, w_so_rs, [1, 2, 3], sab_x2c, &
                                     x2c_kpoints%cell_to_index, fm_struct, para_env, &
                                     x2c_kpoints%para_env_kp, x2c_kpoints%para_env_inter_kp, &
                                     rskp_backend_gemm, &
                                     x2c_kpoints%xkp, x2c_kpoints%nkp_grid, x2c_kpoints%kp_dist, &
                                     mirror_sign=-1)
         response_rs => spin_orbit_rs
         ALLOCATE (response_kp(kplocal, 3))
         DO alpha = 1, 3
            CALL cp_cfm_create(w_so_k(alpha), fm_struct)
         END DO
      END IF

      IF (ALLOCATED(response_kp)) THEN
         DO ikp = 1, kplocal
            DO imatrix = 1, SIZE(response_kp, 2)
               CALL cp_cfm_create(response_kp(ikp, imatrix), fm_struct)
            END DO
            kp => x2c_kpoints%kp_env(ikp)
            t1 = m_walltime()
            ik = x2c_kpoints%kp_range(1) + ikp - 1
            DO imatrix = 1, nmatrix
               CALL rskp_transform_evaluate(transform, imatrix, ik, x2c_kpoints%xkp, &
                                            cfm=operator_k(imatrix))
            END DO
            IF (PRESENT(adjoint_rs)) THEN
               CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                        kp%cpmat(1), operator_k(5), response_kp(ikp, :))
            ELSE
               DO alpha = 1, 3
                  CALL rskp_transform_evaluate(transform_so, alpha, ik, x2c_kpoints%xkp, &
                                               cfm=w_so_k(alpha))
               END DO
               CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                        kp%cpmat(1), w_so=w_so_k, spin_orbit=response_kp(ikp, :))
            END IF
            IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T41,I8,A,I8,T64,A,F9.1)') &
               "X2C| Decoupling at k-point", ik, " of", x2c_kpoints%nkp, "Time [s]", m_walltime() - t1
         END DO
      ELSE
         ! energy only: S, T, V, W of all cells R are held by the transform; C_pμ of the cell,
         ! block diagonal in the atoms, one row block per block of primitive Gaussians; every
         ! k-point decoupled on one MPI rank with LAPACK
         DO img = 1, SIZE(primitive_rs, 2)
            DO imatrix = 1, nmatrix
               CALL dbcsr_clear(primitive_rs(imatrix, img)%matrix)
            END DO
         END DO
         ALLOCATE (contraction_cell(nprim, n_kp))
         contraction_cell(:, :) = z_zero
         DO iblock = 1, nblock
            iatom = block_atom(iblock)
            contraction_cell(prim_offset(iblock):prim_offset(iblock) + prim_size(iblock) - 1, &
                             kp_offset(iatom):kp_offset(iatom) + kp_size(iatom) - 1) = &
               CMPLX(contraction(1:prim_size(iblock), 1:kp_size(iatom), block_kind(iblock)), &
                     KIND=dp)
         END DO
         CALL x2c_correction_kpoints_lapack(x2c_kpoints, transform, operator_k, contraction_cell)
         DEALLOCATE (contraction_cell)
      END IF
      CALL rskp_transform_release(transform)
      DO imatrix = 1, nmatrix
         CALL cp_cfm_release(operator_k(imatrix))
      END DO
      IF (PRESENT(spin_orbit_rs)) THEN
         CALL rskp_transform_release(transform_so)
         DO alpha = 1, 3
            CALL cp_cfm_release(w_so_k(alpha))
         END DO
      END IF

      CALL cp_fm_struct_release(fm_struct)

      ! Δh(R) = Σ_k w_k e^(-ik·R) Δh(k), Ḡ^M_pq(R) and L̃^α_pq(R) likewise
      NULLIFY (fm_struct_all)
      CALL cp_fm_struct_create(fm_struct_all, para_env=para_env, context=blacs_env, &
                               nrow_global=n_kp, ncol_global=n_kp)
      CALL cp_fm_create(fmwork(1), fm_struct_all)
      CALL cp_fm_create(fmwork(2), fm_struct_all)
      ! Δh in the atomic orbitals: blocks of the orbital neighbor list
      correction_nl => sab_x2c
      IF (PRESENT(contraction)) correction_nl => sab_nl
      tempmat => correction_rs(1, 1)%matrix
      CALL kpoint_density_transform(x2c_kpoints, correction_rs, .FALSE., tempmat, correction_nl, &
                                    fmwork)
      IF (ALLOCATED(response_kp)) THEN
         DO imatrix = 1, SIZE(response_kp, 2)
            CALL kpoint_density_transform(x2c_kpoints, response_rs(imatrix:imatrix, :), .FALSE., &
                                          tempmat, sab_x2c, fmwork, cpmat_ext=response_kp(:, imatrix:imatrix))
            DO ikp = 1, kplocal
               CALL cp_cfm_release(response_kp(ikp, imatrix))
            END DO
         END DO
      END IF
      CALL cp_fm_release(fmwork(1))
      CALL cp_fm_release(fmwork(2))
      CALL cp_fm_struct_release(fm_struct_all)

      CALL timestop(handle)

   END SUBROUTINE x2c_correction_kpoints

! **************************************************************************************************
!> \brief Δh_μν(k) = Σ_pq C_pμ Δh_pq(k) C_qν at the k-points of this k-point group with LAPACK,
!>        every k-point on one MPI rank of the group. Every rank decouples as many k-points at the
!>        same time as it has threads, one thread per k-point, or fewer if their matrices do not fit
!>        into the free memory of the node; for a single k-point, LAPACK is called outside of the
!>        parallel region and may use all threads. The k-points go in batches of (ranks in the group) x (k-points at the same time
!>        per rank): S(k), T(k), V(k), W(k) of every k-point of a batch are evaluated distributed
!>        over the group as before and their blocks are sent to the rank that decouples the k-point;
!>        Δh_μν(k) is sent back to the distributed kp_env(:)%cpmat.
!> \param x2c_kpoints ...
!> \param transform Bloch sums of S, T, V, W (rows 1-4 of the transform)
!> \param operator_k distributed S(k), T(k), V(k), W(k), work matrices
!> \param contraction_cell C_pμ of all atoms of the cell
! **************************************************************************************************
   SUBROUTINE x2c_correction_kpoints_lapack(x2c_kpoints, transform, operator_k, contraction_cell)
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      TYPE(rskp_prepared_transform_type), INTENT(INOUT)  :: transform
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT)     :: operator_k
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: contraction_cell

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_kpoints_lapack'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: received, sent
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: correction_ao
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :)                           :: operators
      INTEGER :: first, handle, ikp, imatrix, irank, islot, j, kplocal, my_rank, nao, nbatch, &
         ncol_local, ncol_local_ao, nprim, nrank, nrow_local, nrow_local_ao, nslot, nslot_max, &
         offset, unit_nr
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: k_of_rank, ncol_of_rank, &
                                                            ncol_of_rank_ao, nrow_of_rank, &
                                                            nrow_of_rank_ao, rcount, rdisp, &
                                                            scount, sdisp
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: col_of_rank, col_of_rank_ao, &
                                                            row_of_rank, row_of_rank_ao
      REAL(KIND=dp)                                      :: available_GB, budget, local_size, &
                                                            memory_per_kpoint, numbers_per_kpoint, &
                                                            t1
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(mp_para_env_type), POINTER                    :: para_env_kp

      CALL timeset(routineN, handle)

      unit_nr = cp_logger_get_default_io_unit()
      para_env_kp => x2c_kpoints%para_env_kp
      nrank = para_env_kp%num_pe
      my_rank = para_env_kp%mepos
      kplocal = x2c_kpoints%kp_range(2) - x2c_kpoints%kp_range(1) + 1

      ! rows and columns of the distributed matrices of the primitive Gaussians and of the atomic
      ! orbitals on every rank of the group
      CALL rows_and_columns_of_all_ranks(operator_k(1)%matrix_struct, para_env_kp, nprim, &
                                         nrow_local, ncol_local, nrow_of_rank, ncol_of_rank, &
                                         row_of_rank, col_of_rank)
      CALL rows_and_columns_of_all_ranks(x2c_kpoints%kp_env(1)%density_struct, &
                                         para_env_kp, nao, nrow_local_ao, ncol_local_ao, &
                                         nrow_of_rank_ao, ncol_of_rank_ao, row_of_rank_ao, &
                                         col_of_rank_ao)

      ! k-points that every rank decouples at the same time: one per thread if there are enough
      ! k-points, but at least one; the numbers of the MPI exchange below, sent and received, must
      ! be counted by default integers
      local_size = REAL(nrow_local, dp)*REAL(ncol_local, dp)
      nslot_max = 1
!$    nslot_max = omp_get_max_threads()
      numbers_per_kpoint = REAL(n_operators, dp)* &
                           MAX(REAL(nprim, dp)**2, REAL(nrank, dp)*local_size)
      IF (numbers_per_kpoint > REAL(HUGE(nprim), dp)) THEN
         CPABORT("X2C: matrices too large for the MPI exchange")
      END IF
      nslot_max = MIN(nslot_max, (kplocal + nrank - 1)/nrank, &
                      INT(REAL(HUGE(nprim), dp)/numbers_per_kpoint))
      ! fewer if the free memory (0: not known) is too small; the distributed S(k), T(k), V(k), W(k)
      ! and Δh_μν(k) of all k-points of the group are allocated but not yet written, so that they
      ! still count as free
      memory_per_kpoint = REAL(n_matrices_per_kpoint, dp)*complex_bytes*REAL(nprim, dp)**2
      CALL mp_mem_avail_per_rank_GB(x2c_kpoints%para_env, available_GB)
      IF (available_GB > 0.0_dp) THEN
         budget = budget_after_reserve(available_GB) - complex_bytes* &
                  (REAL(n_operators, dp)*local_size + &
                   REAL(kplocal, dp)*REAL(nrow_local_ao, dp)*REAL(ncol_local_ao, dp))
         IF (memory_per_kpoint > budget) THEN
            CPWARN("X2C: one k-point may not fit into the free memory")
         END IF
         nslot_max = MAX(1, INT(MIN(budget/memory_per_kpoint, REAL(nslot_max, dp))))
      END IF
      CALL para_env_kp%min(nslot_max)
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T71,I10)') &
            "X2C| Number of k-points decoupled at the same time per MPI rank", nslot_max
         WRITE (unit_nr, '(T3,A,T71,F10.1)') "X2C| Memory of these k-points per MPI rank [GB]", &
            REAL(nslot_max, dp)*memory_per_kpoint/bytes_per_GB
      END IF

      ALLOCATE (operators(nprim, nprim, n_operators, nslot_max), correction_ao(nao, nao, nslot_max), &
                k_of_rank(0:nrank - 1), scount(0:nrank - 1), sdisp(0:nrank - 1), &
                rcount(0:nrank - 1), rdisp(0:nrank - 1))

      ! batch of k-points first, ..., first + nbatch - 1 of the group; its j-th k-point is
      ! decoupled on rank MOD(j - 1, nrank) and is number islot = (j - 1)/nrank + 1 there
      DO first = 1, kplocal, nrank*nslot_max
         t1 = m_walltime()
         nbatch = MIN(nrank*nslot_max, kplocal - first + 1)
         DO irank = 0, nrank - 1
            k_of_rank(irank) = (nbatch - irank + nrank - 1)/nrank
         END DO
         nslot = k_of_rank(my_rank)

         ! blocks of S(k), T(k), V(k), W(k) of the batch to the ranks that decouple the k-points
         DO irank = 0, nrank - 1
            scount(irank) = k_of_rank(irank)*n_operators*nrow_local*ncol_local
            rcount(irank) = nslot*n_operators*nrow_of_rank(irank)*ncol_of_rank(irank)
         END DO
         sdisp(0) = 0
         rdisp(0) = 0
         DO irank = 1, nrank - 1
            sdisp(irank) = sdisp(irank - 1) + scount(irank - 1)
            rdisp(irank) = rdisp(irank - 1) + rcount(irank - 1)
         END DO
         ALLOCATE (sent(SUM(scount)), received(SUM(rcount)))
         DO j = 1, nbatch
            irank = MOD(j - 1, nrank)
            islot = (j - 1)/nrank + 1
            DO imatrix = 1, n_operators
               CALL rskp_transform_evaluate(transform, imatrix, &
                                            x2c_kpoints%kp_range(1) + first + j - 2, &
                                            x2c_kpoints%xkp, cfm=operator_k(imatrix))
               offset = sdisp(irank) + ((islot - 1)*n_operators + imatrix - 1)* &
                        nrow_local*ncol_local
               sent(offset + 1:offset + nrow_local*ncol_local) = &
                  RESHAPE(operator_k(imatrix)%local_data(1:nrow_local, &
                                                         1:ncol_local), &
                          [nrow_local*ncol_local])
            END DO
         END DO
         CALL para_env_kp%alltoall(sent, scount, sdisp, received, rcount, rdisp)
         DO irank = 0, nrank - 1
            DO islot = 1, nslot
               DO imatrix = 1, n_operators
                  offset = rdisp(irank) + ((islot - 1)*n_operators + imatrix - 1)* &
                           nrow_of_rank(irank)*ncol_of_rank(irank)
                  operators(row_of_rank(1:nrow_of_rank(irank), irank), &
                            col_of_rank(1:ncol_of_rank(irank), irank), imatrix, islot) = &
                     RESHAPE(received(offset + 1:offset + nrow_of_rank(irank)*ncol_of_rank(irank)), &
                             [nrow_of_rank(irank), ncol_of_rank(irank)])
               END DO
            END DO
         END DO
         DEALLOCATE (sent, received)

         IF (nslot == 1) THEN
            ! no parallel region, not even with an IF clause: OpenBLAS uses only one thread inside
            CALL x2c_correction_at_k_lapack(operators(:, :, 1, 1), operators(:, :, 2, 1), &
                                            operators(:, :, 3, 1), operators(:, :, 4, 1), &
                                            contraction_cell, correction_ao(:, :, 1))
         ELSE
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(nslot, operators, contraction_cell, correction_ao) &
!$OMP            PRIVATE(islot) SCHEDULE(DYNAMIC, 1)
            DO islot = 1, nslot
               CALL x2c_correction_at_k_lapack(operators(:, :, 1, islot), &
                                               operators(:, :, 2, islot), &
                                               operators(:, :, 3, islot), &
                                               operators(:, :, 4, islot), &
                                               contraction_cell, correction_ao(:, :, islot))
            END DO
!$OMP END PARALLEL DO
         END IF

         ! blocks of Δh_μν(k) back to the distributed kp_env(:)%cpmat
         DO irank = 0, nrank - 1
            scount(irank) = nslot*nrow_of_rank_ao(irank)*ncol_of_rank_ao(irank)
            rcount(irank) = k_of_rank(irank)*nrow_local_ao*ncol_local_ao
         END DO
         DO irank = 1, nrank - 1
            sdisp(irank) = sdisp(irank - 1) + scount(irank - 1)
            rdisp(irank) = rdisp(irank - 1) + rcount(irank - 1)
         END DO
         ALLOCATE (sent(SUM(scount)), received(SUM(rcount)))
         DO irank = 0, nrank - 1
            DO islot = 1, nslot
               offset = sdisp(irank) + (islot - 1)*nrow_of_rank_ao(irank)*ncol_of_rank_ao(irank)
               sent(offset + 1:offset + nrow_of_rank_ao(irank)*ncol_of_rank_ao(irank)) = &
                  RESHAPE(correction_ao(row_of_rank_ao(1:nrow_of_rank_ao(irank), irank), &
                                        col_of_rank_ao(1:ncol_of_rank_ao(irank), irank), islot), &
                          [nrow_of_rank_ao(irank)*ncol_of_rank_ao(irank)])
            END DO
         END DO
         CALL para_env_kp%alltoall(sent, scount, sdisp, received, rcount, rdisp)
         DO j = 1, nbatch
            irank = MOD(j - 1, nrank)
            islot = (j - 1)/nrank + 1
            ikp = first + j - 1
            kp => x2c_kpoints%kp_env(ikp)
            offset = rdisp(irank) + (islot - 1)*nrow_local_ao*ncol_local_ao
            kp%cpmat(1)%local_data(1:nrow_local_ao, 1:ncol_local_ao) = &
               RESHAPE(received(offset + 1:offset + nrow_local_ao*ncol_local_ao), [nrow_local_ao, ncol_local_ao])
         END DO
         DEALLOCATE (sent, received)

         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T35,I7,A,I7,A,I7,T64,A,F9.1)') &
            "X2C| Decoupling at k-points", x2c_kpoints%kp_range(1) + first - 1, " -", &
            x2c_kpoints%kp_range(1) + first + nbatch - 2, " of", x2c_kpoints%nkp, &
            "Time [s]", m_walltime() - t1
      END DO

      DEALLOCATE (operators, correction_ao, nrow_of_rank, ncol_of_rank, row_of_rank, col_of_rank, &
                  nrow_of_rank_ao, ncol_of_rank_ao, row_of_rank_ao, col_of_rank_ao, k_of_rank, &
                  scount, sdisp, rcount, rdisp)

      CALL timestop(handle)

   END SUBROUTINE x2c_correction_kpoints_lapack

! **************************************************************************************************
!> \brief Global rows and columns of a distributed n x n matrix on every MPI rank of a group.
!> \param matrix_struct distribution of the matrix
!> \param para_env_kp MPI ranks of the group
!> \param n number of rows and columns
!> \param nrow_local number of rows on this rank
!> \param ncol_local number of columns on this rank
!> \param nrow_of_rank number of rows on every rank
!> \param ncol_of_rank number of columns on every rank
!> \param row_of_rank global rows of every rank
!> \param col_of_rank global columns of every rank
! **************************************************************************************************
   SUBROUTINE rows_and_columns_of_all_ranks(matrix_struct, para_env_kp, n, nrow_local, ncol_local, &
                                            nrow_of_rank, ncol_of_rank, row_of_rank, col_of_rank)
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(mp_para_env_type), POINTER                    :: para_env_kp
      INTEGER, INTENT(OUT)                               :: n, nrow_local, ncol_local
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: nrow_of_rank, ncol_of_rank
      INTEGER, ALLOCATABLE, DIMENSION(:, :), INTENT(OUT) :: row_of_rank, col_of_rank

      INTEGER                                            :: my_rank, nrank
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices

      nrank = para_env_kp%num_pe
      my_rank = para_env_kp%mepos
      CALL cp_fm_struct_get(matrix_struct, nrow_global=n, nrow_local=nrow_local, &
                            ncol_local=ncol_local, row_indices=row_indices, &
                            col_indices=col_indices)
      ALLOCATE (nrow_of_rank(0:nrank - 1), ncol_of_rank(0:nrank - 1), &
                row_of_rank(n, 0:nrank - 1), col_of_rank(n, 0:nrank - 1))
      nrow_of_rank(:) = 0
      ncol_of_rank(:) = 0
      row_of_rank(:, :) = 0
      col_of_rank(:, :) = 0
      nrow_of_rank(my_rank) = nrow_local
      ncol_of_rank(my_rank) = ncol_local
      row_of_rank(1:nrow_local, my_rank) = row_indices(1:nrow_local)
      col_of_rank(1:ncol_local, my_rank) = col_indices(1:ncol_local)
      CALL para_env_kp%sum(nrow_of_rank)
      CALL para_env_kp%sum(ncol_of_rank)
      CALL para_env_kp%sum(row_of_rank)
      CALL para_env_kp%sum(col_of_rank)

   END SUBROUTINE rows_and_columns_of_all_ranks

! **************************************************************************************************
!> \brief X2C at one k-point as x2c_correction_at_k (energy only), whole matrices on one MPI rank,
!>        LAPACK, result in the atomic orbitals. Orthonormal basis X = X_S K:
!>        X_S = U λ^(-1/2) of the eigenvalues λ of S(k) above the threshold, K the eigenvectors of
!>        T' = X_S^† T X_S with eigenvalues κ above the kinetic threshold, so that X^† S X = 1 and
!>        X^† T X = diag(κ). The metric of the modified Dirac equation is then diag(1, κ/(2c^2)) and
!>        the equation becomes the standard eigenvalue problem (C_L, C̃_S) with
!>        C_S = (2c^2/κ)^(1/2) C̃_S,
!>
!>          [ V'                       diag((2c^2 κ)^(1/2))              ]
!>          [ diag((2c^2 κ)^(1/2))     W'_ij/(2 (κ_i κ_j)^(1/2)) - 2c^2 δ_ij ],
!>
!>        V' = X^† V X, W' = X^† W X. With C_L of the positive-energy solutions,
!>
!>          A = C_L (C_L^† C_L)^(-1/2),   Δh' = A ε_+ A^† - diag(κ) - V',
!>          Δh_μν = Σ_ij [C^† S X]_μi Δh'_ij [C^† S X]*_νj.
!> \param s S_pq(k)
!> \param t T_pq(k)
!> \param v V_pq(k)
!> \param w W_pq(k)
!> \param contraction C_pμ of all atoms of the cell
!> \param correction_ao Σ_pq C_pμ [h^X2C_pq(k) - T_pq(k) - V_pq(k)] C_qν
! **************************************************************************************************
   SUBROUTINE x2c_correction_at_k_lapack(s, t, v, w, contraction, correction_ao)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: s, t, v, w, contraction
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: correction_ao

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: a, correction_m, dirac, dirac_vectors, &
                                                            eigenvectors, metric_x, metric_x_ao, &
                                                            t_s, v_m, w_m, work_ao, work_m, &
                                                            work_nm, x, x_s
      INTEGER                                            :: i, j, m, m_s, n, nao
      REAL(KIND=dp)                                      :: c2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: dirac_energies, eigenvalues, kinetic

      n = SIZE(contraction, 1)
      nao = SIZE(contraction, 2)
      c2 = c_light_au**2

      ! X_S = U λ^(-1/2) of the m_s largest eigenvalues of S(k), ascending order
      ALLOCATE (eigenvectors(n, n), eigenvalues(n))
      CALL diag_complex(s, eigenvectors, eigenvalues)
      m_s = COUNT(eigenvalues > overlap_eigenvalue_threshold*eigenvalues(n))
      ALLOCATE (x_s(n, m_s))
      DO i = 1, m_s
         x_s(:, i) = eigenvectors(:, n - m_s + i)/SQRT(eigenvalues(n - m_s + i))
      END DO
      DEALLOCATE (eigenvectors, eigenvalues)

      ! T' = X_S^† T X_S = K diag(κ) K^†, X = X_S K of the κ above the kinetic threshold
      ALLOCATE (work_nm(n, m_s), t_s(m_s, m_s), eigenvectors(m_s, m_s), eigenvalues(m_s))
      CALL zgemm('N', 'N', n, m_s, n, z_one, t, n, x_s, n, z_zero, work_nm, n)
      CALL zgemm('C', 'N', m_s, m_s, n, z_one, x_s, n, work_nm, n, z_zero, t_s, m_s)
      CALL diag_complex(t_s, eigenvectors, eigenvalues)
      m = COUNT(eigenvalues > kinetic_eigenvalue_threshold*eigenvalues(m_s))
      ALLOCATE (x(n, m), kinetic(m))
      kinetic(:) = eigenvalues(m_s - m + 1:m_s)
      CALL zgemm('N', 'N', n, m, m_s, z_one, x_s, n, eigenvectors(1, m_s - m + 1), m_s, z_zero, &
                 x, n)
      DEALLOCATE (work_nm, t_s, eigenvectors, eigenvalues, x_s)

      ! V' = X^† V X, W' = X^† W X
      ALLOCATE (work_nm(n, m), v_m(m, m), w_m(m, m))
      CALL zgemm('N', 'N', n, m, n, z_one, v, n, x, n, z_zero, work_nm, n)
      CALL zgemm('C', 'N', m, m, n, z_one, x, n, work_nm, n, z_zero, v_m, m)
      CALL zgemm('N', 'N', n, m, n, z_one, w, n, x, n, z_zero, work_nm, n)
      CALL zgemm('C', 'N', m, m, n, z_one, x, n, work_nm, n, z_zero, w_m, m)

      ! modified Dirac equation as a standard eigenvalue problem, energies in ascending order
      ALLOCATE (dirac(2*m, 2*m), dirac_vectors(2*m, 2*m), dirac_energies(2*m))
      dirac(:, :) = z_zero
      dirac(1:m, 1:m) = v_m(:, :)
      DO j = 1, m
         dirac(j, m + j) = SQRT(2.0_dp*c2*kinetic(j))
         dirac(m + j, j) = dirac(j, m + j)
         DO i = 1, m
            dirac(m + i, m + j) = w_m(i, j)/(2.0_dp*SQRT(kinetic(i)*kinetic(j)))
         END DO
         dirac(m + j, m + j) = dirac(m + j, m + j) - 2.0_dp*c2
      END DO
      DEALLOCATE (w_m, work_nm)
      CALL diag_complex(dirac, dirac_vectors, dirac_energies)
      DEALLOCATE (dirac)

      ! A = C_L (C_L^† C_L)^(-1/2), C_L = rows 1..m, columns m+1..2m of the eigenvectors
      ALLOCATE (work_m(m, m), eigenvectors(m, m), eigenvalues(m), a(m, m))
      CALL zgemm('C', 'N', m, m, m, z_one, dirac_vectors(1, m + 1), 2*m, dirac_vectors(1, m + 1), &
                 2*m, z_zero, work_m, m)
      CALL diag_complex(work_m, eigenvectors, eigenvalues)
      IF (eigenvalues(1) <= 0.0_dp) CPABORT("X2C: large components are linearly dependent")
      DO i = 1, m
         eigenvectors(:, i) = eigenvectors(:, i)*eigenvalues(i)**(-0.25_dp)
      END DO
      CALL zgemm('N', 'C', m, m, m, z_one, eigenvectors, m, eigenvectors, m, z_zero, work_m, m)
      CALL zgemm('N', 'N', m, m, m, z_one, dirac_vectors(1, m + 1), 2*m, work_m, m, z_zero, a, m)

      ! Δh' = A ε_+ A^† - diag(κ) - V'
      ALLOCATE (correction_m(m, m))
      DO i = 1, m
         work_m(:, i) = a(:, i)*dirac_energies(m + i)
      END DO
      CALL zgemm('N', 'C', m, m, m, z_one, work_m, m, a, m, z_zero, correction_m, m)
      correction_m(:, :) = correction_m(:, :) - v_m(:, :)
      DO i = 1, m
         correction_m(i, i) = correction_m(i, i) - kinetic(i)
      END DO

      ! Δh_μν = Σ_ij [C^† S X]_μi Δh'_ij [C^† S X]*_νj
      ALLOCATE (metric_x(n, m), metric_x_ao(nao, m), work_ao(nao, m))
      CALL zgemm('N', 'N', n, m, n, z_one, s, n, x, n, z_zero, metric_x, n)
      CALL zgemm('C', 'N', nao, m, n, z_one, contraction, n, metric_x, n, z_zero, metric_x_ao, nao)
      CALL zgemm('N', 'N', nao, m, m, z_one, metric_x_ao, nao, correction_m, m, z_zero, &
                 work_ao, nao)
      CALL zgemm('N', 'C', nao, nao, m, z_one, work_ao, nao, metric_x_ao, nao, z_zero, &
                 correction_ao, nao)

      DEALLOCATE (a, correction_m, dirac_vectors, dirac_energies, eigenvectors, eigenvalues, &
                  kinetic, metric_x, metric_x_ao, v_m, work_ao, work_m, x)

   END SUBROUTINE x2c_correction_at_k_lapack

! **************************************************************************************************
!> \brief X2C at one k-point, full matrices of one k-point group. In the crystal, diffuse primitive
!>        Gaussians of neighbouring atoms can be nearly linearly dependent although every atom's own
!>        set is orthonormal. The metric of the modified Dirac equation then contains T(k)/(2c^2)
!>        with eigenvalues down to λ_min(S) T/(2c^2), and its Cholesky decomposition loses all
!>        digits of the large components. The equation is therefore solved in the orthonormal basis
!>        of the eigenvectors U_pi of S_pq(k) with eigenvalues λ_i above the threshold:
!>
!>          X_pi = U_pi λ_i^(-1/2),   M'_ij = Σ_pq X*_pi M_pq X_qj   (M = T, V, W),   S' = 1,
!>
!>          Δh_pq = Σ_ij [S X]_pi Δh'_ij [S X]*_qj,
!>
!>        Of the X_pi, the combinations with a kinetic energy far below the
!>        largest one are left out as well (eigenvectors of T'_ij). Forces are computed in the
!>        primitive Gaussians and need all λ_i above the threshold. The spin-orbit matrices are
!>        transformed as Δh: W'^α = X^† W^α X in, L̃^α = [S X] L̃'^α [S X]^† out.
!> \param s S_pq(k)
!> \param t T_pq(k)
!> \param v V_pq(k)
!> \param w W_pq(k)
!> \param correction h^X2C_pq(k) - T_pq(k) - V_pq(k)
!> \param density P̃_pq(k), for forces
!> \param adjoint Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W, for forces
!> \param w_so W^α_pq(k) = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q>(k), α = x, y, z, for spin-orbit matrices
!> \param spin_orbit L̃^α_pq(k) = -[B^†(k) W^α(k) B(k)]_pq/(4c^2), B as in
!>        modified_dirac_equation_at_k; not with forces
! **************************************************************************************************
   SUBROUTINE x2c_correction_at_k(s, t, v, w, correction, density, adjoint, w_so, spin_orbit)
      TYPE(cp_cfm_type), INTENT(IN)                      :: s, t, v, w
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: correction
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: density
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: adjoint
      TYPE(cp_cfm_type), DIMENSION(3), INTENT(IN), &
         OPTIONAL                                        :: w_so
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: spin_orbit

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_at_k'

      INTEGER                                            :: alpha, handle, m, m_s, n
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues, kinetic_eigenvalues
      TYPE(cp_cfm_type)                                  :: correction_m, eigenvectors, &
                                                            kinetic_vectors, metric_x, s_m, t_m, &
                                                            v_m, w_m, work_n, work_nm, x, x_s
      TYPE(cp_cfm_type), DIMENSION(3)                    :: spin_orbit_m, w_so_m
      TYPE(cp_fm_struct_type), POINTER                   :: struct_m, struct_n, struct_nm

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(s, nrow_global=n, matrix_struct=struct_n)
      CALL cp_cfm_create(eigenvectors, struct_n)
      CALL cp_cfm_create(work_n, struct_n)
      ALLOCATE (eigenvalues(n))
      CALL cp_cfm_to_cfm(s, work_n)
      ! eigenvalues in ascending order
      CALL cp_cfm_heevd(work_n, eigenvectors, eigenvalues)
      m = COUNT(eigenvalues > overlap_eigenvalue_threshold*eigenvalues(n))

      IF (PRESENT(adjoint)) THEN
         CPASSERT(.NOT. PRESENT(spin_orbit))
         IF (m < n) CPABORT("X2C forces: linearly dependent primitive Gaussians")
         CALL modified_dirac_equation_at_k(s, t, v, w, correction, density, adjoint)
      ELSE
         ! X = U λ^(-1/2) of the m largest eigenvalues of S(k)
         NULLIFY (struct_m, struct_nm)
         CALL cp_fm_struct_create(struct_m, template_fmstruct=struct_n, nrow_global=m, &
                                  ncol_global=m)
         CALL cp_fm_struct_create(struct_nm, template_fmstruct=struct_n, nrow_global=n, &
                                  ncol_global=m)
         CALL cp_cfm_create(x_s, struct_nm)
         CALL cp_cfm_create(work_nm, struct_nm)
         CALL cp_cfm_create(t_m, struct_m)
         CALL cp_cfm_create(kinetic_vectors, struct_m)
         CALL cp_cfm_to_cfm(eigenvectors, x_s, m, n - m + 1, 1)
         CALL cp_cfm_column_scale(x_s, CMPLX(1.0_dp/SQRT(eigenvalues(n - m + 1:n)), 0.0_dp, &
                                             KIND=dp))

         ! X ← X U^T with the eigenvectors U^T_ij of T'_ij above the kinetic threshold
         ALLOCATE (kinetic_eigenvalues(m))
         CALL orthonormal_basis_matrix(t, x_s, work_nm, t_m)
         CALL cp_cfm_heevd(t_m, kinetic_vectors, kinetic_eigenvalues)
         m_s = m
         m = COUNT(kinetic_eigenvalues > kinetic_eigenvalue_threshold*kinetic_eigenvalues(m_s))
         CALL cp_cfm_release(t_m)
         CALL cp_cfm_release(work_nm)
         CALL cp_fm_struct_release(struct_m)
         CALL cp_fm_struct_release(struct_nm)
         CALL cp_fm_struct_create(struct_m, template_fmstruct=struct_n, nrow_global=m, &
                                  ncol_global=m)
         CALL cp_fm_struct_create(struct_nm, template_fmstruct=struct_n, nrow_global=n, &
                                  ncol_global=m)
         CALL cp_cfm_create(x, struct_nm)
         CALL cp_cfm_gemm('N', 'N', n, m, m_s, z_one, x_s, kinetic_vectors, z_zero, x, &
                          b_first_col=m_s - m + 1)
         CALL cp_cfm_release(x_s)
         CALL cp_cfm_release(kinetic_vectors)
         DEALLOCATE (kinetic_eigenvalues)

         CALL cp_cfm_create(metric_x, struct_nm)
         CALL cp_cfm_create(work_nm, struct_nm)
         CALL cp_cfm_create(s_m, struct_m)
         CALL cp_cfm_create(t_m, struct_m)
         CALL cp_cfm_create(v_m, struct_m)
         CALL cp_cfm_create(w_m, struct_m)
         CALL cp_cfm_create(correction_m, struct_m)
         CALL cp_cfm_gemm('N', 'N', n, m, n, z_one, s, x, z_zero, metric_x)

         CALL cp_cfm_set_all(s_m, z_zero, z_one)
         CALL orthonormal_basis_matrix(t, x, work_nm, t_m)
         CALL orthonormal_basis_matrix(v, x, work_nm, v_m)
         CALL orthonormal_basis_matrix(w, x, work_nm, w_m)
         IF (PRESENT(spin_orbit)) THEN
            DO alpha = 1, 3
               CALL cp_cfm_create(w_so_m(alpha), struct_m)
               CALL cp_cfm_create(spin_orbit_m(alpha), struct_m)
               CALL orthonormal_basis_matrix(w_so(alpha), x, work_nm, w_so_m(alpha))
            END DO
            CALL modified_dirac_equation_at_k(s_m, t_m, v_m, w_m, correction_m, w_so=w_so_m, &
                                              spin_orbit=spin_orbit_m)
            DO alpha = 1, 3
               CALL cp_cfm_gemm('N', 'N', n, m, m, z_one, metric_x, spin_orbit_m(alpha), z_zero, &
                                work_nm)
               CALL cp_cfm_gemm('N', 'C', n, n, m, z_one, work_nm, metric_x, z_zero, &
                                spin_orbit(alpha))
               CALL cp_cfm_release(w_so_m(alpha))
               CALL cp_cfm_release(spin_orbit_m(alpha))
            END DO
         ELSE
            CALL modified_dirac_equation_at_k(s_m, t_m, v_m, w_m, correction_m)
         END IF
         CALL cp_cfm_gemm('N', 'N', n, m, m, z_one, metric_x, correction_m, z_zero, work_nm)
         CALL cp_cfm_gemm('N', 'C', n, n, m, z_one, work_nm, metric_x, z_zero, correction)

         CALL cp_cfm_release(x)
         CALL cp_cfm_release(metric_x)
         CALL cp_cfm_release(work_nm)
         CALL cp_cfm_release(s_m)
         CALL cp_cfm_release(t_m)
         CALL cp_cfm_release(v_m)
         CALL cp_cfm_release(w_m)
         CALL cp_cfm_release(correction_m)
         CALL cp_fm_struct_release(struct_m)
         CALL cp_fm_struct_release(struct_nm)
      END IF

      CALL cp_cfm_release(eigenvectors)
      CALL cp_cfm_release(work_n)

      CALL timestop(handle)

   END SUBROUTINE x2c_correction_at_k

! **************************************************************************************************
!> \brief M'_ij = Σ_pq X*_pi M_pq X_qj
!> \param matrix M_pq
!> \param x X_pi
!> \param work n x m
!> \param matrix_orthonormal M'_ij
! **************************************************************************************************
   SUBROUTINE orthonormal_basis_matrix(matrix, x, work, matrix_orthonormal)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix, x
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: work, matrix_orthonormal

      INTEGER                                            :: m, n

      CALL cp_cfm_get_info(x, nrow_global=n, ncol_global=m)
      CALL cp_cfm_gemm('N', 'N', n, m, n, z_one, matrix, x, z_zero, work)
      CALL cp_cfm_gemm('C', 'N', m, m, n, z_one, x, work, z_zero, matrix_orthonormal)

   END SUBROUTINE orthonormal_basis_matrix

! **************************************************************************************************
!> \brief Modified Dirac equation and X2C at one k-point, full matrices of one k-point group:
!>
!>          [ V        T       ] [C_L]   [ S   0        ] [C_L]
!>          [ T   W/(4c^2) - T ] [C_S] = [ 0   T/(2c^2) ] [C_S] ε,
!>
!>          h^X2C = A ε_+ A^†,   A = S C_L (C_L^† S C_L)^(-1/2),
!>
!>        C_L, ε_+: large components and energies of the positive-energy solutions
!>        (renormalisation as in PySCF, x2c._x2c1e_get_hcore). Returns h^X2C - T - V and, if
!>        asked for, either Ḡ^M for forces or the spin-orbit matrices L̃^α of X2C.
!> \param s S_pq(k)
!> \param t T_pq(k)
!> \param v V_pq(k)
!> \param w W_pq(k)
!> \param correction h^X2C_pq(k) - T_pq(k) - V_pq(k)
!> \param density P̃_pq(k), for forces
!> \param adjoint Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W of E(k) = Re Tr[P̃(k) (h^X2C(k) - T(k) - V(k))], for forces
!> \param w_so W^α_pq(k) = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q>(k), α = x, y, z, for spin-orbit matrices
!> \param spin_orbit L̃^α_pq(k) = -[B^†(k) W^α(k) B(k)]_pq/(4c^2) with B = C_S A^†, C_S: small
!>        components of the positive-energy solutions; B maps the coefficients of a two-component
!>        orbital to those of its small component (B = X R in the usual notation of X2C)
! **************************************************************************************************
   SUBROUTINE modified_dirac_equation_at_k(s, t, v, w, correction, density, adjoint, w_so, &
                                           spin_orbit)
      TYPE(cp_cfm_type), INTENT(IN)                      :: s, t, v, w
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: correction
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: density
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: adjoint
      TYPE(cp_cfm_type), DIMENSION(3), INTENT(IN), &
         OPTIONAL                                        :: w_so
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: spin_orbit

      CHARACTER(LEN=*), PARAMETER :: routineN = 'modified_dirac_equation_at_k'

      INTEGER                                            :: alpha, handle, n, n_dependent
      REAL(KIND=dp)                                      :: c2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: energies
      TYPE(cp_blacs_env_type), POINTER                   :: context
      TYPE(cp_cfm_type)                                  :: a, dirac, eigenvectors, metric, &
                                                            metric_c_l, small_component_map, work, &
                                                            work_n
      TYPE(cp_fm_struct_type), POINTER                   :: struct_2n, struct_n

      CALL timeset(routineN, handle)

      context => s%matrix_struct%context

      CALL cp_cfm_get_info(s, nrow_global=n, matrix_struct=struct_n)
      c2 = c_light_au**2
      NULLIFY (struct_2n)
      CALL cp_fm_struct_create(struct_2n, template_fmstruct=struct_n, nrow_global=2*n, &
                               ncol_global=2*n)
      CALL cp_cfm_create(dirac, struct_2n)
      CALL cp_cfm_create(metric, struct_2n)
      CALL cp_cfm_create(eigenvectors, struct_2n)
      CALL cp_cfm_create(work, struct_2n)
      CALL cp_cfm_create(work_n, struct_n)
      CALL cp_cfm_create(metric_c_l, struct_n)
      CALL cp_cfm_create(a, struct_n)
      ALLOCATE (energies(2*n))

      ! modified Dirac equation
      CALL cp_cfm_set_all(dirac, z_zero)
      CALL cp_cfm_set_all(metric, z_zero)
      CALL cp_cfm_to_cfm_submat_general(v, dirac, n, n, 1, 1, 1, 1, context)
      CALL cp_cfm_to_cfm_submat_general(t, dirac, n, n, 1, 1, 1, n + 1, context)
      CALL cp_cfm_to_cfm_submat_general(t, dirac, n, n, 1, 1, n + 1, 1, context)
      CALL cp_cfm_to_cfm(w, work_n)
      CALL cp_cfm_scale_and_add(CMPLX(1.0_dp/(4.0_dp*c2), 0.0_dp, KIND=dp), work_n, -z_one, t)
      CALL cp_cfm_to_cfm_submat_general(work_n, dirac, n, n, 1, 1, n + 1, n + 1, context)
      CALL cp_cfm_to_cfm_submat_general(s, metric, n, n, 1, 1, 1, 1, context)
      CALL cp_cfm_to_cfm(t, work_n)
      CALL cp_cfm_scale_and_add(CMPLX(1.0_dp/(2.0_dp*c2), 0.0_dp, KIND=dp), work_n)
      CALL cp_cfm_to_cfm_submat_general(work_n, metric, n, n, 1, 1, n + 1, n + 1, context)
      CALL cp_cfm_geeig(dirac, metric, eigenvectors, energies, work)

      ! S C_L and C_L^† S C_L, C_L = rows 1..n, columns n+1..2n of the eigenvectors
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, s, eigenvectors, z_zero, metric_c_l, &
                       b_first_col=n + 1, b_first_row=1)
      CALL cp_cfm_gemm('C', 'N', n, n, n, z_one, eigenvectors, metric_c_l, z_zero, work_n, &
                       a_first_col=n + 1, a_first_row=1)
      CALL cp_cfm_power(work_n, exponent=-0.5_dp, threshold=0.0_dp, n_dependent=n_dependent)
      IF (n_dependent > 0) CPABORT("X2C: large components are linearly dependent")

      ! A = S C_L (C_L^† S C_L)^(-1/2), h^X2C = A ε_+ A^†
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, metric_c_l, work_n, z_zero, a)
      CALL cp_cfm_to_cfm(a, work_n)
      CALL cp_cfm_column_scale(work_n, CMPLX(energies(n + 1:2*n), 0.0_dp, KIND=dp))
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work_n, a, z_zero, correction)
      CALL cp_cfm_scale_and_add(z_one, correction, -z_one, t)
      CALL cp_cfm_scale_and_add(z_one, correction, -z_one, v)

      ! L̃^α = -B^† W^α B/(4c^2), B = C_S A^†, C_S: rows n+1..2n (small components) of the columns
      ! n+1..2n (positive-energy solutions) of the eigenvectors
      IF (PRESENT(spin_orbit)) THEN
         CALL cp_cfm_create(small_component_map, struct_n)
         CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, eigenvectors, a, z_zero, small_component_map, &
                          a_first_col=n + 1, a_first_row=n + 1)
         DO alpha = 1, 3
            CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, w_so(alpha), small_component_map, z_zero, &
                             work_n)
            CALL cp_cfm_gemm('C', 'N', n, n, n, CMPLX(-1.0_dp/(4.0_dp*c2), 0.0_dp, KIND=dp), &
                             small_component_map, work_n, z_zero, spin_orbit(alpha))
         END DO
         CALL cp_cfm_release(small_component_map)
      END IF

      IF (PRESENT(adjoint)) THEN
         CALL x2c_adjoint_at_k(s, t, v, w, density, eigenvectors, energies, adjoint)
      END IF

      CALL cp_cfm_release(dirac)
      CALL cp_cfm_release(metric)
      CALL cp_cfm_release(eigenvectors)
      CALL cp_cfm_release(work)
      CALL cp_cfm_release(work_n)
      CALL cp_cfm_release(metric_c_l)
      CALL cp_cfm_release(a)
      CALL cp_fm_struct_release(struct_2n)

      CALL timestop(handle)

   END SUBROUTINE modified_dirac_equation_at_k

! **************************************************************************************************
!> \brief Derivatives of E(k) = Re Tr[P̃(k) (h^X2C(k) - T(k) - V(k))] with respect to the matrices
!>        M = S, T, V, W of the primitive Gaussians at one k-point (reverse mode),
!>
!>          dE(k) = Re Tr[Ḡ^S dS + Ḡ^T dT + Ḡ^V dV + Ḡ^W dW].
!>
!>        h^X2C is written with the coupling X = C_S C_L^-1 of the positive-energy solutions (equal
!>        to A ε_+ A^† of x2c_correction_at_k):
!>
!>          L = V + T X + X^† T + X^† B X,   B = W/(4c^2) - T,   S̃ = S + X^† T X/(2c^2),
!>          Z = S^(-1/2) S̃ S^(-1/2),
!>          h^X2C = S^(1/2) Z^(-1/2) S^(-1/2) L S^(-1/2) Z^(-1/2) S^(1/2).
!>
!>        Derivatives of the matrix functions S^(±1/2), Z^(-1/2) from their eigenvalues (Daleckii
!>        and Krein); the derivative of X from first-order perturbation theory of the modified
!>        Dirac equation, which couples positive to negative-energy solutions only:
!>
!>          dX = (C_S- - X C_L-) Q C_L+^-1,   Q_ij = [C_-^† (dH - ε_+j dM) C_+]_ij/(ε_+j - ε_-i),
!>
!>        H, M: left and right matrix of the modified Dirac equation; energy gaps about 2c^2.
!> \param s S_pq(k)
!> \param t T_pq(k)
!> \param v V_pq(k)
!> \param w W_pq(k)
!> \param density P̃_pq(k)
!> \param eigenvectors solutions (C_L, C_S) of the modified Dirac equation, negative energies first
!> \param energies ε of the modified Dirac equation
!> \param adjoint Ḡ^S, Ḡ^T, Ḡ^V, Ḡ^W
! **************************************************************************************************
   SUBROUTINE x2c_adjoint_at_k(s, t, v, w, density, eigenvectors, energies, adjoint)
      TYPE(cp_cfm_type), INTENT(IN)                      :: s, t, v, w, density, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: energies
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT)     :: adjoint

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'x2c_adjoint_at_k'

      INTEGER                                            :: handle, imatrix, n
      REAL(KIND=dp)                                      :: c2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: s_eig, z_eig
      TYPE(cp_blacs_env_type), POINTER                   :: context
      TYPE(cp_cfm_type)                                  :: b, bx, cl_inv, cl_neg, cl_pos, cs_neg, &
                                                            cs_pos, g_l, g_lp, g_q, g_qi, g_st, &
                                                            g_y, g_z, k_x, l, lp, q, qi, s_vec, &
                                                            st, tx, work, work2, x, y, z_vec

      CALL timeset(routineN, handle)

      context => eigenvectors%matrix_struct%context

      CALL cp_cfm_get_info(s, nrow_global=n)
      c2 = c_light_au**2
      CALL cp_cfm_create(b, s%matrix_struct)
      CALL cp_cfm_create(bx, s%matrix_struct)
      CALL cp_cfm_create(cl_inv, s%matrix_struct)
      CALL cp_cfm_create(cl_neg, s%matrix_struct)
      CALL cp_cfm_create(cl_pos, s%matrix_struct)
      CALL cp_cfm_create(cs_neg, s%matrix_struct)
      CALL cp_cfm_create(cs_pos, s%matrix_struct)
      CALL cp_cfm_create(g_l, s%matrix_struct)
      CALL cp_cfm_create(g_lp, s%matrix_struct)
      CALL cp_cfm_create(g_q, s%matrix_struct)
      CALL cp_cfm_create(g_qi, s%matrix_struct)
      CALL cp_cfm_create(g_st, s%matrix_struct)
      CALL cp_cfm_create(g_y, s%matrix_struct)
      CALL cp_cfm_create(g_z, s%matrix_struct)
      CALL cp_cfm_create(k_x, s%matrix_struct)
      CALL cp_cfm_create(l, s%matrix_struct)
      CALL cp_cfm_create(lp, s%matrix_struct)
      CALL cp_cfm_create(q, s%matrix_struct)
      CALL cp_cfm_create(qi, s%matrix_struct)
      CALL cp_cfm_create(s_vec, s%matrix_struct)
      CALL cp_cfm_create(st, s%matrix_struct)
      CALL cp_cfm_create(tx, s%matrix_struct)
      CALL cp_cfm_create(work, s%matrix_struct)
      CALL cp_cfm_create(work2, s%matrix_struct)
      CALL cp_cfm_create(x, s%matrix_struct)
      CALL cp_cfm_create(y, s%matrix_struct)
      CALL cp_cfm_create(z_vec, s%matrix_struct)
      ALLOCATE (s_eig(n), z_eig(n))

      ! large and small components of the negative (-) and positive (+) solutions,
      ! X = C_S+ C_L+^-1
      CALL cp_cfm_to_cfm_submat_general(eigenvectors, cl_neg, n, n, 1, 1, 1, 1, context)
      CALL cp_cfm_to_cfm_submat_general(eigenvectors, cs_neg, n, n, n + 1, 1, 1, 1, context)
      CALL cp_cfm_to_cfm_submat_general(eigenvectors, cl_pos, n, n, 1, n + 1, 1, 1, context)
      CALL cp_cfm_to_cfm_submat_general(eigenvectors, cs_pos, n, n, n + 1, n + 1, 1, 1, context)
      CALL cp_cfm_to_cfm(cl_pos, cl_inv)
      CALL cp_cfm_lu_invert(cl_inv)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, cs_pos, cl_inv, z_zero, x)

      ! L = V + T X + X^† T + X^† B X, S̃ = S + X^† T X/(2c^2)
      CALL cp_cfm_to_cfm(w, b)
      CALL cp_cfm_scale_and_add(CMPLX(1.0_dp/(4.0_dp*c2), 0.0_dp, KIND=dp), b, -z_one, t)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, t, x, z_zero, tx)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, b, x, z_zero, bx)
      CALL cp_cfm_gemm('C', 'N', n, n, n, z_one, x, bx, z_zero, l)
      CALL cp_cfm_to_cfm(tx, work)
      CALL cp_cfm_hermitian_part(work, work2)
      CALL cp_cfm_scale_and_add(z_one, l, CMPLX(2.0_dp, 0.0_dp, KIND=dp), work)
      CALL cp_cfm_scale_and_add(z_one, l, z_one, v)
      CALL cp_cfm_to_cfm(s, st)
      CALL cp_cfm_gemm('C', 'N', n, n, n, CMPLX(1.0_dp/(2.0_dp*c2), 0.0_dp, KIND=dp), x, tx, &
                       z_one, st)

      ! Q = S^(1/2), Q^-1 = S^(-1/2), Y = Z^(-1/2), L' = Q^-1 L Q^-1
      CALL cp_cfm_to_cfm(s, work)
      CALL cp_cfm_heevd(work, s_vec, s_eig)
      CALL cp_cfm_column_scale(work, CMPLX(SQRT(s_eig), 0.0_dp, KIND=dp), source=s_vec)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, s_vec, z_zero, q)
      CALL cp_cfm_column_scale(work, CMPLX(1.0_dp/SQRT(s_eig), 0.0_dp, KIND=dp), source=s_vec)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, s_vec, z_zero, qi)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, st, qi, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, qi, work, z_zero, work2)
      CALL cp_cfm_heevd(work2, z_vec, z_eig)
      CALL cp_cfm_column_scale(work, CMPLX(1.0_dp/SQRT(z_eig), 0.0_dp, KIND=dp), source=z_vec)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, z_vec, z_zero, y)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, l, qi, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, qi, work, z_zero, lp)

      ! h = Q Y L' Y Q: Ḡ_L' = Y Q P Q Y, Ḡ_Y = L' Y Q P Q + h.c., Ḡ_Q = P Q Y L' Y + h.c.
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, density, q, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, q, work, z_zero, work2)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, work2, y, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, y, work, z_zero, g_lp)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, y, work2, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, CMPLX(2.0_dp, 0.0_dp, KIND=dp), lp, work, z_zero, g_y)
      CALL cp_cfm_hermitian_part(g_y, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, lp, y, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, y, work, z_zero, work2)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, q, work2, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, CMPLX(2.0_dp, 0.0_dp, KIND=dp), density, work, z_zero, &
                       g_q)
      CALL cp_cfm_hermitian_part(g_q, work)

      ! Z = Q^-1 S̃ Q^-1: Ḡ_S̃ = Q^-1 Ḡ_Z Q^-1, Ḡ_Q^-1 = Ḡ_Z Q^-1 S̃ + Ḡ_L' Q^-1 L + h.c.,
      ! Ḡ_L = Q^-1 Ḡ_L' Q^-1
      CALL daleckii_krein(z_vec, z_eig, kernel_inverse_sqrt, g_y, g_z, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, g_z, qi, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, qi, work, z_zero, g_st)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, g_lp, qi, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, qi, work, z_zero, g_l)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, qi, st, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, CMPLX(2.0_dp, 0.0_dp, KIND=dp), g_z, work, z_zero, g_qi)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, qi, l, z_zero, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, CMPLX(2.0_dp, 0.0_dp, KIND=dp), g_lp, work, z_one, g_qi)
      CALL cp_cfm_hermitian_part(g_qi, work)

      ! Ḡ^S = DK(S^(1/2))[Ḡ_Q] + DK(S^(-1/2))[Ḡ_Q^-1] + Ḡ_S̃
      CALL daleckii_krein(s_vec, s_eig, kernel_sqrt, g_q, adjoint(1), work)
      CALL daleckii_krein(s_vec, s_eig, kernel_inverse_sqrt, g_qi, work2, work)
      CALL cp_cfm_scale_and_add(z_one, adjoint(1), z_one, work2)
      CALL cp_cfm_scale_and_add(z_one, adjoint(1), z_one, g_st)

      ! Ḡ^T = X Ḡ_S̃ X^†/(2c^2) + X Ḡ_L + Ḡ_L X^† - X Ḡ_L X^†, Ḡ^V = Ḡ_L, Ḡ^W = X Ḡ_L X^†/(4c^2)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, x, g_st, z_zero, work)
      CALL cp_cfm_gemm('N', 'C', n, n, n, CMPLX(1.0_dp/(2.0_dp*c2), 0.0_dp, KIND=dp), work, x, &
                       z_zero, adjoint(2))
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, x, g_l, z_zero, work)
      CALL cp_cfm_to_cfm(work, work2)
      CALL cp_cfm_hermitian_part(work2, k_x)
      CALL cp_cfm_scale_and_add(z_one, adjoint(2), CMPLX(2.0_dp, 0.0_dp, KIND=dp), work2)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, x, z_zero, work2)
      CALL cp_cfm_scale_and_add(z_one, adjoint(2), -z_one, work2)
      CALL cp_cfm_to_cfm(g_l, adjoint(3))
      CALL cp_cfm_to_cfm(work2, adjoint(4))
      CALL cp_cfm_scale(CMPLX(1.0_dp/(4.0_dp*c2), 0.0_dp, KIND=dp), adjoint(4))

      ! dE = Re Tr[K dX], K = 2 Ḡ_L (T + X^† B) + Ḡ_S̃ X^† T/c^2
      CALL cp_cfm_transpose(bx, 'C', work)
      CALL cp_cfm_scale_and_add(z_one, work, z_one, t)
      CALL cp_cfm_gemm('N', 'N', n, n, n, CMPLX(2.0_dp, 0.0_dp, KIND=dp), g_l, work, z_zero, k_x)
      CALL cp_cfm_gemm('N', 'C', n, n, n, CMPLX(1.0_dp/c2, 0.0_dp, KIND=dp), g_st, tx, z_one, k_x)

      ! J = C_L+^-1 K (C_S- - X C_L-), Y_ab = J_ab/(ε_+a - ε_-b)
      CALL cp_cfm_to_cfm(cs_neg, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, -z_one, x, cl_neg, z_one, work)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, k_x, work, z_zero, work2)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, cl_inv, work2, z_zero, y)
      CALL scale_elements_by_eigenvalue_kernel(y, energies(n + 1:2*n), energies(1:n), &
                                               kernel_inverse_energy_gap)

      ! Ḡ_H = C_+ Y C_-^†, Ḡ_M = C_+ ε_+ Y C_-^† in blocks of H = [[V, T], [T, B]] and
      ! M = [[S, 0], [0, T/(2c^2)]]: Ḡ^V += Ḡ_H,LL, Ḡ^T += Ḡ_H,LS + Ḡ_H,SL - Ḡ_H,SS - Ḡ_M,SS/(2c^2),
      ! Ḡ^W += Ḡ_H,SS/(4c^2), Ḡ^S -= Ḡ_M,LL
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, cl_pos, y, z_zero, work)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, cl_neg, z_one, adjoint(3))
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, cs_neg, z_one, adjoint(2))
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, cs_pos, y, z_zero, work)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, cl_neg, z_one, adjoint(2))
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, cs_neg, z_zero, work2)
      CALL cp_cfm_scale_and_add(z_one, adjoint(2), -z_one, work2)
      CALL cp_cfm_scale_and_add(z_one, adjoint(4), CMPLX(1.0_dp/(4.0_dp*c2), 0.0_dp, KIND=dp), &
                                work2)
      CALL cp_cfm_column_scale(cl_pos, CMPLX(energies(n + 1:2*n), 0.0_dp, KIND=dp))
      CALL cp_cfm_column_scale(cs_pos, CMPLX(energies(n + 1:2*n), 0.0_dp, KIND=dp))
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, cl_pos, y, z_zero, work)
      CALL cp_cfm_gemm('N', 'C', n, n, n, -z_one, work, cl_neg, z_one, adjoint(1))
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, cs_pos, y, z_zero, work)
      CALL cp_cfm_gemm('N', 'C', n, n, n, CMPLX(-1.0_dp/(2.0_dp*c2), 0.0_dp, KIND=dp), work, &
                       cs_neg, z_one, adjoint(2))

      ! Δh = h^X2C - T - V
      CALL cp_cfm_scale_and_add(z_one, adjoint(2), -z_one, density)
      CALL cp_cfm_scale_and_add(z_one, adjoint(3), -z_one, density)
      DO imatrix = 1, 4
         CALL cp_cfm_hermitian_part(adjoint(imatrix), work)
      END DO

      CALL cp_cfm_release(b)
      CALL cp_cfm_release(bx)
      CALL cp_cfm_release(cl_inv)
      CALL cp_cfm_release(cl_neg)
      CALL cp_cfm_release(cl_pos)
      CALL cp_cfm_release(cs_neg)
      CALL cp_cfm_release(cs_pos)
      CALL cp_cfm_release(g_l)
      CALL cp_cfm_release(g_lp)
      CALL cp_cfm_release(g_q)
      CALL cp_cfm_release(g_qi)
      CALL cp_cfm_release(g_st)
      CALL cp_cfm_release(g_y)
      CALL cp_cfm_release(g_z)
      CALL cp_cfm_release(k_x)
      CALL cp_cfm_release(l)
      CALL cp_cfm_release(lp)
      CALL cp_cfm_release(q)
      CALL cp_cfm_release(qi)
      CALL cp_cfm_release(s_vec)
      CALL cp_cfm_release(st)
      CALL cp_cfm_release(tx)
      CALL cp_cfm_release(work)
      CALL cp_cfm_release(work2)
      CALL cp_cfm_release(x)
      CALL cp_cfm_release(y)
      CALL cp_cfm_release(z_vec)

      CALL timestop(handle)

   END SUBROUTINE x2c_adjoint_at_k

! **************************************************************************************************
!> \brief Derivative of f(A) = A^(1/2) or A^(-1/2) of a Hermitian matrix A = U diag(a) U^† in
!>        reverse mode (Daleckii and Krein): Ḡ_A = U [(U^† Ḡ_f U) ∘ Γ] U^†,
!>        Γ_ij = (f(a_i) - f(a_j))/(a_i - a_j).
!> \param eigenvectors U
!> \param eigenvalues a
!> \param kernel kernel_sqrt or kernel_inverse_sqrt
!> \param g_f Ḡ_f
!> \param g_a Ḡ_A
!> \param work ...
! **************************************************************************************************
   SUBROUTINE daleckii_krein(eigenvectors, eigenvalues, kernel, g_f, g_a, work)
      TYPE(cp_cfm_type), INTENT(IN)                      :: eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenvalues
      INTEGER, INTENT(IN)                                :: kernel
      TYPE(cp_cfm_type), INTENT(IN)                      :: g_f
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: g_a, work

      INTEGER                                            :: n

      n = SIZE(eigenvalues)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, g_f, eigenvectors, z_zero, work)
      CALL cp_cfm_gemm('C', 'N', n, n, n, z_one, eigenvectors, work, z_zero, g_a)
      CALL scale_elements_by_eigenvalue_kernel(g_a, eigenvalues, eigenvalues, kernel)
      CALL cp_cfm_gemm('N', 'N', n, n, n, z_one, eigenvectors, g_a, z_zero, work)
      CALL cp_cfm_gemm('N', 'C', n, n, n, z_one, work, eigenvectors, z_zero, g_a)

   END SUBROUTINE daleckii_krein

! **************************************************************************************************
!> \brief matrix_ij -> Γ_ij matrix_ij with Γ_ij from the eigenvalues a_i (rows) and b_j (columns):
!>        kernel_sqrt: 1/(a_i^(1/2) + b_j^(1/2)),
!>        kernel_inverse_sqrt: -1/(a_i^(1/2) b_j^(1/2) (a_i^(1/2) + b_j^(1/2))),
!>        kernel_inverse_energy_gap: 1/(a_i - b_j).
!> \param matrix ...
!> \param eigenvalues_row a
!> \param eigenvalues_col b
!> \param kernel ...
! **************************************************************************************************
   SUBROUTINE scale_elements_by_eigenvalue_kernel(matrix, eigenvalues_row, eigenvalues_col, kernel)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenvalues_row, eigenvalues_col
      INTEGER, INTENT(IN)                                :: kernel

      INTEGER                                            :: icol, irow, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: a, b, factor

      CALL cp_cfm_get_info(matrix, nrow_local=nrow_local, ncol_local=ncol_local, &
                           row_indices=row_indices, col_indices=col_indices)
      DO icol = 1, ncol_local
         b = eigenvalues_col(col_indices(icol))
         DO irow = 1, nrow_local
            a = eigenvalues_row(row_indices(irow))
            SELECT CASE (kernel)
            CASE (kernel_sqrt)
               factor = 1.0_dp/(SQRT(a) + SQRT(b))
            CASE (kernel_inverse_sqrt)
               factor = -1.0_dp/(SQRT(a)*SQRT(b)*(SQRT(a) + SQRT(b)))
            CASE (kernel_inverse_energy_gap)
               factor = 1.0_dp/(a - b)
            CASE DEFAULT
               CPABORT("Unknown kernel")
            END SELECT
            matrix%local_data(irow, icol) = factor*matrix%local_data(irow, icol)
         END DO
      END DO

   END SUBROUTINE scale_elements_by_eigenvalue_kernel

! **************************************************************************************************
!> \brief M_μν(R) += Σ_pq C_pμ M̃_pq(R) C_qν for every block of a matrix M̃_pq(R) of the primitive
!>        Gaussians in the cells R of X2C, added to the cell R of the SCF; C is block diagonal in
!>        the atoms, so every DBCSR block (a, b) is contracted on its own, on the rank that owns
!>        it, and sent to the rank that owns the block (A, B) of the atoms. A block (a, b), a < b,
!>        of one atom A also stands for M̃_ba(-R) = ±M̃_ab(R)^T (+: symmetric, -: antisymmetric
!>        M), added to M_AA(-R). Without C: M_μν(R) += M̃_μν(R) of a matrix M̃ of the atomic
!>        orbitals with the blocks of M.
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

      CHARACTER                                          :: matrix_type
      INTEGER                                            :: iatom, ibk, iblock, img, img_ao, &
                                                            img_ao_minus_r, ipass, jatom, jbk, &
                                                            jblock, nao_a, nao_b, nsa, nsb, owner, &
                                                            pos_int, pos_real
      INTEGER, ALLOCATABLE, DIMENSION(:) :: recv_count_int, recv_count_real, recv_displ_int, &
         recv_displ_real, recv_int, send_count_int, send_count_real, send_displ_int, &
         send_displ_real, send_fill_int, send_fill_real, send_int
      INTEGER, DIMENSION(3)                              :: cell
      INTEGER, DIMENSION(:), POINTER                     :: ao_size
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: transpose_sign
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

      CALL dbcsr_get_info(matrix_ao(1)%matrix, matrix_type=matrix_type, row_blk_size=ao_size)
      transpose_sign = 1.0_dp
      IF (matrix_type == dbcsr_type_antisymmetric) transpose_sign = -1.0_dp

      ! pass 1: numbers for every owner of an atom block; pass 2: [A, B, cell of the SCF] and
      ! C_a^T M̃_ab(R) C_b of every block (a, b) of this rank
      ALLOCATE (send_count_int(0:para_env%num_pe - 1), send_count_real(0:para_env%num_pe - 1), &
                send_displ_int(0:para_env%num_pe - 1), send_displ_real(0:para_env%num_pe - 1), &
                send_fill_int(0:para_env%num_pe - 1), send_fill_real(0:para_env%num_pe - 1), &
                recv_count_int(0:para_env%num_pe - 1), recv_count_real(0:para_env%num_pe - 1), &
                recv_displ_int(0:para_env%num_pe - 1), recv_displ_real(0:para_env%num_pe - 1))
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
         DO img = 1, nimg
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
                     transpose_sign*RESHAPE(TRANSPOSE(block_contracted), [nao_a*nao_b])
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

   END SUBROUTINE add_x2c_matrix_to_scf_cells

! **************************************************************************************************
!> \brief Density matrix in the primitive Gaussians, P̃_pq(R) = Σ_μν C_pμ P_μν(R) C_qν, for every
!>        block (a, b) of the primitive matrices, from the block (A, B) of their atoms; the
!>        inverse of add_x2c_matrix_to_scf_cells, so that
!>        Σ_R Σ_μν P_μν(R) ΔT_μν(R) = Σ_R Σ_pq P̃_pq(R) [Δh_pq(R) + D_pq(R)].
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
!>        three-centre integrals V, W, D with the nucleus C: derivatives with respect to A and B,
!>        C by translation. The block pairs are divided over the MPI ranks as in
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
         ipair_cell, irow, iset, jatom, jblock, jset, katom, kkind, maxco, maxcop, maxl, mepos, &
         natom, ncoa, ncoa_c, ncoap, ncob, ncob_c, ncobp, nkind, nmy_pair_cell, npair_cell, nsa, &
         nsb, nsgf_max, nthread, owner
      INTEGER(KIND=int_8)                                :: pos_real
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: my_pos_real, numbers_from_owner
      INTEGER, ALLOCATABLE, DIMENSION(:) :: atom_of_kind, count_block, kind_of, my_owner, &
         my_pos_block, recv_count_real, recv_displ_real, send_count_real, send_displ_real, &
         send_fill
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: pair_blocks_cell
      INTEGER, DIMENSION(:), POINTER                     :: block_size
      LOGICAL                                            :: found, use_virial
      REAL(KIND=dp)                                      :: background, dab, dac, darwin_prefactor, &
                                                            dbc, energy_background, f0
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ff, nucleus_radius, recv_real, &
                                                            send_real, zeff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: gradient, gradient_thread, pair_rab, &
                                                            pvp_work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dsab, integrals, pab_plus, sab, sabc, &
                                                            vab_plus, verf, vnab_plus, vnuc, &
                                                            weight, weight_block, weight_transposed
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: sabdc, sdabc
      REAL(KIND=dp), DIMENSION(3)                        :: fa, fa_darwin, fb, fc, fc_darwin, rab, &
                                                            rac, rbc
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
      IF (SUM(numbers_from_owner) > HUGE(0)) THEN
         CPABORT("X2C forces: more than 2^31 numbers for one MPI rank")
      END IF
      ALLOCATE (send_count_real(0:para_env%num_pe - 1), send_displ_real(0:para_env%num_pe - 1), &
                recv_count_real(0:para_env%num_pe - 1), recv_displ_real(0:para_env%num_pe - 1), &
                send_fill(0:para_env%num_pe - 1))
      recv_count_real(:) = INT(numbers_from_owner(:))
      send_count_real(:) = 0
      DO ipair_cell = 1, npair_cell
         irow = MIN(pair_blocks_cell(1, ipair_cell), pair_blocks_cell(2, ipair_cell))
         icol = MAX(pair_blocks_cell(1, ipair_cell), pair_blocks_cell(2, ipair_cell))
         CALL dbcsr_get_stored_coordinates(adjoint_rs(1, 1)%matrix, irow, icol, owner)
         IF (owner /= para_env%mepos) CYCLE
         dest = MOD(ipair_cell - 1, para_env%num_pe)
         send_count_real(dest) = send_count_real(dest) + &
                                 n_primitive_matrices*block_size(irow)*block_size(icol)
      END DO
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

      ! largest l, block and number of Cartesian primitive functions of one set, with l and with
      ! l + 1
      maxl = 0
      nsgf_max = 0
      maxco = 0
      maxcop = 0
      DO ibk = 1, nkind*n_exponent_ranges
         basis_a => range_basis(ibk)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_a)) CYCLE
         maxl = MAX(maxl, MAXVAL(basis_a%lmax))
         nsgf_max = MAX(nsgf_max, basis_a%nsgf)
         DO iset = 1, basis_a%nset
            maxco = MAX(maxco, basis_a%npgf(iset)*ncoset(basis_a%lmax(iset)))
            maxcop = MAX(maxcop, basis_a%npgf(iset)*ncoset(basis_a%lmax(iset) + 1))
         END DO
      END DO
      ! W with the A or B shell raised by one: angular momenta up to l + 2
      CALL init_orbital_pointers(maxl + 3)
      darwin_prefactor = pi/(2.0_dp*c_light_au**2)*(screening_exponent/pi)**1.5_dp

      ALLOCATE (gradient(3, natom))
      gradient(:, :) = 0.0_dp
      pv_thread(:, :) = 0.0_dp
      nthread = 1
!$    nthread = omp_get_max_threads()
      CALL neighbor_list_iterator_create(nucleus_iterator, sac_x2c, search=.TRUE., nthread=nthread)

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(nmy_pair_cell, para_env, pair_blocks_cell, pair_rab, particle_set, range_basis, &
!$OMP        nkind, block_atom, block_kind, nucleus_iterator, nucleus_radius, zeff, maxl, &
!$OMP        nsgf_max, maxco, maxcop, ncoset, my_pos_real, recv_real, natom, darwin_prefactor, &
!$OMP        use_virial, gradient) &
!$OMP PRIVATE(imy, ipair_cell, iblock, jblock, iatom, jatom, ikind, rab, basis_a, basis_b, dab, &
!$OMP         iset, jset, &
!$OMP         ncoa, ncob, ncoa_c, ncob_c, ncoap, ncobp, kkind, katom, rac, dac, rbc, &
!$OMP         dbc, nsa, nsb, &
!$OMP         imatrix, pos_real, mepos, f0, fa, fb, fc, fa_darwin, fc_darwin, weight_block, &
!$OMP         weight, weight_transposed, sab, dsab, &
!$OMP         vab_plus, vnab_plus, pab_plus, integrals, sabc, sdabc, sabdc, pvp_work, verf, vnuc, &
!$OMP         ff, gradient_thread) &
!$OMP REDUCTION(+:pv_thread)
      mepos = 0
!$    mepos = omp_get_thread_num()
      ! spherical weights of the block pair, Cartesian weights of one pair of sets
      ALLOCATE (weight_block(nsgf_max, nsgf_max, n_primitive_matrices), &
                weight(maxco, maxco, n_primitive_matrices), &
                weight_transposed(maxco, maxco, 2), &
                sab(maxco, maxco, 1), dsab(maxco, maxco, 3), &
                vab_plus(maxcop, maxcop, 1), vnab_plus(maxcop, maxcop, 1), &
                pab_plus(maxcop, maxcop, 1), integrals(maxcop, maxcop, 2), &
                sabc(maxco, maxco, 1), sdabc(maxco, maxco, 1, 3), sabdc(maxco, maxco, 1, 3), &
                pvp_work(ncoset(maxl + 1), ncoset(maxl + 1)), &
                verf(ncoset(maxl + 2), ncoset(maxl + 2), 2*maxl + 5), &
                vnuc(ncoset(maxl + 2), ncoset(maxl + 2), 2*maxl + 5), ff(0:2*maxl + 5), &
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
         dab = NORM2(rab)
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

         DO iset = 1, basis_a%nset
            IF (basis_a%npgf(iset) == 0) CYCLE
            ncoa = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset))
            ncoa_c = basis_a%npgf(iset)*(ncoset(basis_a%lmax(iset)) - &
                                         ncoset(basis_a%lmin(iset) - 1))
            ncoap = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset) + 1)
            DO jset = 1, basis_b%nset
               IF (basis_b%npgf(jset) == 0) CYCLE
               ncob = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset))
               ncob_c = basis_b%npgf(jset)*(ncoset(basis_b%lmax(jset)) - &
                                            ncoset(basis_b%lmin(jset) - 1))
               ncobp = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset) + 1)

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

               ! V, W and D of all screened nuclei C: ∂/∂A and ∂/∂B from the integrals with the A or
               ! B shell raised by one, ∂χ_a/∂A_x = 2ζ χ_(a+1_x) - a_x χ_(a-1_x)
               DO kkind = 1, nkind
                  CALL nl_set_sub_iterator(nucleus_iterator, ikind, kkind, iatom, mepos=mepos)
                  DO WHILE (nl_sub_iterate(nucleus_iterator, mepos=mepos) == 0)
                     CALL get_iterator_info(nucleus_iterator, jatom=katom, r=rac, mepos=mepos)
                     dac = NORM2(rac)
                     rbc(:) = rac(:) - rab(:)
                     dbc = NORM2(rbc)
                     vab_plus(1:ncoap, 1:ncob, 1) = 0.0_dp
                     vnab_plus(1:ncoap, 1:ncob, 1) = 0.0_dp
                     pab_plus(1:ncoap, 1:ncob, 1) = 0.0_dp
                     CALL verfc(basis_a%lmax(iset) + 1, basis_a%npgf(iset), basis_a%zet(:, iset), &
                                basis_a%pgf_radius(:, iset), MAX(basis_a%lmin(iset) - 1, 0), &
                                basis_b%lmax(jset), basis_b%npgf(jset), basis_b%zet(:, jset), &
                                basis_b%pgf_radius(:, jset), basis_b%lmin(jset), &
                                screening_exponent, nucleus_radius(kkind), zeff(kkind), &
                                zeff(kkind)*(screening_exponent/pi)**1.5_dp, &
                                rab, dab**2, rac, dac**2, dbc**2, vab_plus(:, :, 1), verf, &
                                vnuc, ff, vnabc=vnab_plus(:, :, 1), pVp_sum=pab_plus(:, :, 1), &
                                pVp=pvp_work, dkh_erfc=.TRUE.)
                     integrals(1:ncoap, 1:ncob, 1) = vab_plus(1:ncoap, 1:ncob, 1) + &
                                                     vnab_plus(1:ncoap, 1:ncob, 1)
                     integrals(1:ncoap, 1:ncob, 2) = pab_plus(1:ncoap, 1:ncob, 1)
                     fa(:) = gradient_of_first_function(weight(1:ncoa, 1:ncob, 3:4), integrals, &
                                                        basis_a%lmax(iset), basis_a%lmin(iset), &
                                                        basis_a%npgf(iset), basis_a%zet(:, iset))
                     vab_plus(1:ncobp, 1:ncoa, 1) = 0.0_dp
                     vnab_plus(1:ncobp, 1:ncoa, 1) = 0.0_dp
                     pab_plus(1:ncobp, 1:ncoa, 1) = 0.0_dp
                     CALL verfc(basis_b%lmax(jset) + 1, basis_b%npgf(jset), basis_b%zet(:, jset), &
                                basis_b%pgf_radius(:, jset), MAX(basis_b%lmin(jset) - 1, 0), &
                                basis_a%lmax(iset), basis_a%npgf(iset), basis_a%zet(:, iset), &
                                basis_a%pgf_radius(:, iset), basis_a%lmin(iset), &
                                screening_exponent, nucleus_radius(kkind), zeff(kkind), &
                                zeff(kkind)*(screening_exponent/pi)**1.5_dp, &
                                -rab, dab**2, rbc, dbc**2, dac**2, vab_plus(:, :, 1), verf, &
                                vnuc, ff, vnabc=vnab_plus(:, :, 1), pVp_sum=pab_plus(:, :, 1), &
                                pVp=pvp_work, dkh_erfc=.TRUE.)
                     integrals(1:ncobp, 1:ncoa, 1) = vab_plus(1:ncobp, 1:ncoa, 1) + &
                                                     vnab_plus(1:ncobp, 1:ncoa, 1)
                     integrals(1:ncobp, 1:ncoa, 2) = pab_plus(1:ncobp, 1:ncoa, 1)
                     DO imatrix = 1, 2
                        weight_transposed(1:ncob, 1:ncoa, imatrix) = &
                           TRANSPOSE(weight(1:ncoa, 1:ncob, imatrix + 2))
                     END DO
                     fb(:) = gradient_of_first_function(weight_transposed(1:ncob, 1:ncoa, :), &
                                                        integrals, basis_b%lmax(jset), &
                                                        basis_b%lmin(jset), basis_b%npgf(jset), &
                                                        basis_b%zet(:, jset))
                     sabc(1:ncoa, 1:ncob, 1) = 0.0_dp
                     sdabc(1:ncoa, 1:ncob, 1, :) = 0.0_dp
                     sabdc(1:ncoa, 1:ncob, 1, :) = 0.0_dp
                     CALL overlap3(basis_a%lmax(iset), basis_a%npgf(iset), basis_a%zet(:, iset), &
                                   basis_a%pgf_radius(:, iset), basis_a%lmin(iset), &
                                   basis_b%lmax(jset), basis_b%npgf(jset), basis_b%zet(:, jset), &
                                   basis_b%pgf_radius(:, jset), basis_b%lmin(jset), &
                                   0, 1, [screening_exponent], [nucleus_radius(kkind)], 0, &
                                   rab, dab, rac, dac, rbc, dbc, sabc, sdabc=sdabc, sabdc=sabdc)
                     fa_darwin(:) = darwin_prefactor*zeff(kkind)* &
                                    trace_with_weight(weight(:, :, darwin_row), sdabc(:, :, 1, :), &
                                                      ncoa, ncob)
                     fc_darwin(:) = darwin_prefactor*zeff(kkind)* &
                                    trace_with_weight(weight(:, :, darwin_row), sabdc(:, :, 1, :), &
                                                      ncoa, ncob)
                     ! D: ∂/∂B by translation; V, W: ∂/∂C by translation
                     fa(:) = fa(:) + fa_darwin(:)
                     fb(:) = fb(:) - fa_darwin(:) - fc_darwin(:)
                     fc(:) = -fa(:) - fb(:)
                     gradient_thread(:, iatom) = gradient_thread(:, iatom) + f0*fa(:)
                     gradient_thread(:, jatom) = gradient_thread(:, jatom) + f0*fb(:)
                     gradient_thread(:, katom) = gradient_thread(:, katom) + f0*fc(:)
                     IF (use_virial) THEN
                        CALL virial_pair_force(pv_thread, f0, fa, rac)
                        CALL virial_pair_force(pv_thread, f0, fb, rbc)
                     END IF
                  END DO
               END DO
            END DO
         END DO
      END DO
!$OMP END DO
!$OMP CRITICAL(x2c_forces_critical)
      gradient(:, :) = gradient(:, :) + gradient_thread(:, :)
!$OMP END CRITICAL(x2c_forces_critical)
      DEALLOCATE (weight_block, weight, weight_transposed, sab, dsab, vab_plus, vnab_plus, &
                  pab_plus, integrals, sabc, sdabc, sabdc, pvp_work, verf, vnuc, ff, &
                  gradient_thread)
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
!> \brief Σ_m Σ_ab w^m_ab ∂I^m_ab/∂A_i of integrals I^m_ab = <a|O^m|b> over the Cartesian
!>        primitive Gaussians a of centre A, from the integrals I^m over the shells of A raised by
!>        one: ∂χ_a/∂A_i = 2ζ χ_(a+1_i) - a_i χ_(a-1_i).
!> \param weight w^m_ab (functions a of A from l = 0, stride ncoset(la_max) per primitive)
!> \param integrals I^m with the shells of A raised by one (stride ncoset(la_max + 1))
!> \param la_max ...
!> \param la_min ...
!> \param npgfa ...
!> \param zeta ...
!> \return ...
! **************************************************************************************************
   FUNCTION gradient_of_first_function(weight, integrals, la_max, la_min, npgfa, zeta) &
      RESULT(gradient)
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: weight, integrals
      INTEGER, INTENT(IN)                                :: la_max, la_min, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zeta
      REAL(KIND=dp), DIMENSION(3)                        :: gradient

      INTEGER                                            :: ax, ay, az, coa, i, ipgf, la, na, nap, &
                                                            ncob
      INTEGER, DIMENSION(3)                              :: a, a_minus, a_plus

      ncob = SIZE(weight, 2)
      gradient(:) = 0.0_dp
      DO ipgf = 1, npgfa
         na = (ipgf - 1)*ncoset(la_max)
         nap = (ipgf - 1)*ncoset(la_max + 1)
         DO la = la_min, la_max
            DO ax = 0, la
               DO ay = 0, la - ax
                  az = la - ax - ay
                  a(:) = [ax, ay, az]
                  coa = coset(ax, ay, az)
                  DO i = 1, 3
                     a_plus(:) = a(:)
                     a_plus(i) = a(i) + 1
                     a_minus(:) = a(:)
                     a_minus(i) = MAX(a(i) - 1, 0)
                     gradient(i) = gradient(i) + &
                                   2.0_dp*zeta(ipgf)* &
                                   SUM(weight(na + coa, 1:ncob, :)* &
                                       integrals(nap + coset(a_plus(1), a_plus(2), a_plus(3)), &
                                                 1:ncob, :))
                     IF (a(i) > 0) THEN
                        gradient(i) = gradient(i) - REAL(a(i), dp)* &
                                      SUM(weight(na + coa, 1:ncob, :)* &
                                          integrals(nap + coset(a_minus(1), a_minus(2), &
                                                                a_minus(3)), 1:ncob, :))
                     END IF
                  END DO
               END DO
            END DO
         END DO
      END DO

   END FUNCTION gradient_of_first_function

! **************************************************************************************************
!> \brief L^α_μν(R) = f_μν Σ_pq C_pμ L̃^α_pq(R) C_qν, α = x, y, z, in the atomic orbitals
!>        ϕ_μ = Σ_p C_pμ χ_p, with the screened-nuclear-spin-orbit factor
!>        f_μν = 1 - sqrt(Q(l_μ)/Z_μ) sqrt(Q(l_ν)/Z_ν) for the two-electron spin-orbit terms
!>        (Z_μ, l_μ: nuclear charge of the atom and angular momentum of ϕ_μ; Q(l): function
!>        screening_charge). C is block diagonal in the atoms, so every DBCSR block is contracted
!>        on its own.
!> \param qs_env ...
!> \param x2c_kpoints cells R of the primitive matrices (not associated: Γ point)
!> \param nimg number of cells R of the primitive matrices
!> \param block_atom atom of every block of the primitive Gaussians
!> \param block_kind block kind of every block of the primitive Gaussians
!> \param contraction C_pμ of every block kind, (primitive Gaussian p, atomic orbital μ, block
!>        kind)
!> \param spin_orbit_rs L̃^α_pq(R) (α, cell R), blocks a ≤ b
!> \param matrix_t kinetic energy matrix of one cell R, template of the spin-orbit matrices
!> \param sab_nl symmetric neighbor list of the orbital basis that defines the blocks of matrix_t
!> \param soc_matrix_rs L^α_μν(R) (α, cell R of the SCF), allocated here (the matrices of the
!>        previous positions of the atoms are deallocated); k-points: antisymmetric DBCSR
!>        matrices, Γ point only: matrices without symmetry, both as
!>        V_SOC_xyz_from_pseudopotential
! **************************************************************************************************
   SUBROUTINE spin_orbit_matrices_in_atomic_orbitals(qs_env, x2c_kpoints, nimg, block_atom, &
                                                     block_kind, contraction, spin_orbit_rs, &
                                                     matrix_t, sab_nl, soc_matrix_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_atom, block_kind
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: contraction
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: spin_orbit_rs
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_t
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: soc_matrix_rs

      INTEGER                                            :: alpha, iatom, ikind, img, iset, ishell, &
                                                            jatom, jkind, mu, nimages, nkind, nu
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
                      dft_control=dft_control)
      nimages = dft_control%nimages

      ! sqrt(Q(l_μ)/Z_μ) of every atomic orbital ϕ_μ of every kind (every kind has an all-electron
      ! potential: primitive_basis_and_contraction aborts otherwise)
      ALLOCATE (sqrt_q_over_z(SIZE(contraction, 2), nkind))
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
      ! Σ_pq C_pμ L̃^α_pq(R) C_qν and the factor f_μν of every element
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
                                          soc_antisymmetric(alpha, :), block_atom, block_kind, &
                                          contraction)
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
      IF (nimages == 1) THEN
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

   END SUBROUTINE spin_orbit_matrices_in_atomic_orbitals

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
