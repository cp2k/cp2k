!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Spin-free exact two-component (X2C) one-electron Hamiltonian, also with k-points.
!>
!>        The modified Dirac equation of the one-electron Hamiltonian is solved in the uncontracted
!>        primitive Gaussians χ_p of the orbital basis (K. G. Dyall, J. Chem. Phys. 106, 9618
!>        (1997); W. Kutzelnigg and W. Liu, J. Chem. Phys. 123, 241102 (2005)):
!>
!>          [ V        T             ] [C_L]   [ S   0        ] [C_L]
!>          [ T   W/(4c^2) - T       ] [C_S] = [ 0   T/(2c^2) ] [C_S] ε,
!>
!>        S_pq, T_pq, V_pq: overlap, kinetic energy and nuclear attraction of χ_p and χ_q,
!>        W_pq = <∇χ_p|V|∇χ_q> (spin-free part of (σ·p)V(σ·p)). The positive-energy solutions
!>        give the X2C Hamiltonian h^X2C_pq. The difference
!>
!>          Δh_μν = Σ_pq C_pμ [h^X2C - T - V]_pq C_qν,
!>
!>        with ϕ_μ(r) = Σ_p C_pμ χ_p(r) the atomic orbitals, is added to the kinetic energy matrix.
!>        With k-points, all matrices carry a k-point k (Bloch sums over cells R) and Δh_pq(k) is
!>        transformed back to the cells R of the orbital basis.
!>
!>        Nuclear attraction in the decoupling: every nucleus is screened, -Z erfc(α r)/r. A
!>        constant shift of V does not change Δh, and the smooth part Z erf(α r)/r is nearly
!>        constant where the relativistic correction is large (close to the nuclei).
!>
!>        Parallelisation: the matrices of the primitive Gaussians in real space are DBCSR matrices
!>        with the blocks of the orbital neighbor list. The decoupling uses full matrices: at the
!>        Γ point distributed over all MPI ranks, with k-points one k-point at a time in each
!>        k-point group; the groups are as small as the memory allows.
!> \par History
!>      12.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE x2c_hamiltonian_correction
   USE ai_kinetic,                      ONLY: kinetic
   USE ai_overlap,                      ONLY: overlap_ab
   USE ai_overlap3,                     ONLY: overlap3
   USE ai_verfc,                        ONLY: verfc
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind
   USE basis_set_types,                 ONLY: create_primitive_basis_set,&
                                              deallocate_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_gemm,&
                                              cp_cfm_scale_and_add
   USE cp_cfm_diag,                     ONLY: cp_cfm_geeig,&
                                              cp_cfm_power
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_set_all,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_to_fm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_create, dbcsr_desymmetrize, dbcsr_distribution_type, dbcsr_get_block_p, &
        dbcsr_get_info, dbcsr_get_stored_coordinates, dbcsr_iterator_blocks_left, &
        dbcsr_iterator_next_block, dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, &
        dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry, &
        dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_to_fm_submat_general,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE external_potential_types,        ONLY: all_potential_type,&
                                              get_potential
   USE input_section_types,             ONLY: section_vals_val_get
   USE kinds,                           ONLY: dp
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
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: init_orbital_pointers,&
                                              ncoset
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: c_light_au
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_mo_types,                     ONLY: allocate_mo_set,&
                                              deallocate_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: &
        get_iterator_info, get_neighbor_list_set_p, neighbor_list_iterate, &
        neighbor_list_iterator_create, neighbor_list_iterator_p_type, &
        neighbor_list_iterator_release, neighbor_list_set_p_type, nl_set_sub_iterator, &
        nl_sub_iterate, release_neighbor_list_sets
   USE qs_neighbor_lists,               ONLY: atom2d_cleanup,&
                                              build_neighbor_lists,&
                                              local_atoms_type,&
                                              pair_radius_setup

!$ USE OMP_LIB, ONLY: omp_get_max_threads, &
!$                    omp_get_thread_num
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'x2c_hamiltonian_correction'

   ! exponent α^2 of the screened nucleus -Z erfc(α r)/r in the decoupling, α = 0.3 bohr^-1;
   ! with the Darwin term of the smooth part, ZnO changes by less than 0.4 meV against
   ! α = 0.1 bohr^-1
   REAL(KIND=dp), PARAMETER, PRIVATE    :: screening_exponent = 0.09_dp

   ! memory in bytes per MPI rank for the full matrices of one X2C decoupling; sets the size of the
   ! k-point groups of the decoupling
   REAL(KIND=dp), PARAMETER, PRIVATE    :: decoupling_memory_per_rank = 5.0E8_dp

   ! rows of the real-space matrices of the primitive Gaussians: S, T, V, W, Darwin term D
   INTEGER, PARAMETER, PRIVATE          :: n_primitive_matrices = 5, darwin_row = 5

   PUBLIC :: add_x2c_correction_to_kinetic_matrix

CONTAINS

! **************************************************************************************************
!> \brief Adds the X2C correction Δh_μν(R) to the kinetic energy matrix T_μν(R).
!> \param qs_env ...
!> \param matrix_t kinetic energy matrix, one matrix per cell R
!> \param sab_nl symmetric neighbor list of the orbital basis that defines the blocks of matrix_t
!> \param nimages number of cells R; 1: Γ point only
!> \param cell_to_index index of cell R in matrix_t (only used with nimages > 1)
! **************************************************************************************************
   SUBROUTINE add_x2c_correction_to_kinetic_matrix(qs_env, matrix_t, sab_nl, nimages, cell_to_index)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_t
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      INTEGER, INTENT(IN)                                :: nimages
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_x2c_correction_to_kinetic_matrix'

      INTEGER                                            :: handle, ikind, nimg_prim, nkind
      LOGICAL                                            :: do_symmetric
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: contraction
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: correction_rs, primitive_rs
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: prim_basis
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, nkind=nkind)
      CALL get_neighbor_list_set_p(neighbor_list_sets=sab_nl, symmetric=do_symmetric)
      CPASSERT(do_symmetric)

      ! 1. uncontracted primitive Gaussians χ_p of every kind and the contraction coefficients
      !
      !      ϕ_μ(r) = Σ_p C_pμ χ_p(r)
      !
      ALLOCATE (prim_basis(nkind))
      CALL primitive_basis_and_contraction(qs_env, prim_basis, contraction)

      ! 2. k-mesh of the decoupling, N_i = 2 max|R_i| + 1, full mesh without symmetry, k-point
      !    groups as in the SCF; Γ point only: k = 0, cells R summed in one matrix
      !
      NULLIFY (x2c_kpoints)
      nimg_prim = 1
      IF (nimages > 1) CALL create_x2c_kpoints(qs_env, sab_nl, prim_basis, x2c_kpoints, nimg_prim)

      ! 3. S_pq(R), T_pq(R), V_pq(R) and W_pq(R) = <∇χ_p|V|∇χ_q(R)> of the primitive Gaussians,
      !    V = Σ_A -Z_A erfc(α |r - R_A|)/|r - R_A| (screened nuclei), and the Darwin term of the
      !    smooth nuclear charges Z_A erf(α |r - R_A|)/|r - R_A| left out of V,
      !
      !      D_pq(R) = π/(2c^2) Σ_A Z_A (α^2/π)^(3/2) <χ_p|exp(-α^2 |r - R_A|^2)|χ_q(R)>
      !
      CALL create_primitive_matrices(qs_env, sab_nl, prim_basis, n_primitive_matrices, nimg_prim, &
                                     primitive_rs)
      CALL primitive_matrices_real_space(qs_env, sab_nl, prim_basis, x2c_kpoints, nimg_prim, &
                                         primitive_rs)

      ! 4. modified Dirac equation at every k-point k of the mesh,
      !
      !      Δh_pq(k) = [h^X2C(k) - T(k) - V(k)]_pq,
      !      Δh_pq(R) = Σ_k w_k e^(-ik·R) Δh_pq(k)
      !
      CALL create_primitive_matrices(qs_env, sab_nl, prim_basis, 1, nimg_prim, correction_rs)
      IF (nimages == 1) THEN
         CALL x2c_correction_gamma(qs_env, primitive_rs, correction_rs)
      ELSE
         CALL x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, primitive_rs, correction_rs)
      END IF

      ! 5. T_μν(R) += Σ_pq C_pμ [Δh_pq(R) + D_pq(R)] C_qν
      !
      CALL add_correction_to_kinetic_matrix(qs_env, matrix_t, nimages, cell_to_index, x2c_kpoints, &
                                            nimg_prim, contraction, primitive_rs, correction_rs)

      CALL dbcsr_deallocate_matrix_set(primitive_rs)
      CALL dbcsr_deallocate_matrix_set(correction_rs)
      IF (ASSOCIATED(x2c_kpoints)) CALL kpoint_release(x2c_kpoints)
      DO ikind = 1, nkind
         CALL deallocate_gto_basis_set(prim_basis(ikind)%gto_basis_set)
      END DO

      CALL timestop(handle)

   END SUBROUTINE add_x2c_correction_to_kinetic_matrix

! **************************************************************************************************
!> \brief Uncontracted basis χ_p of every kind and contraction coefficients C_pμ of the orbital
!>        basis, ϕ_μ = Σ_p C_pμ χ_p, from the one-centre overlaps: C = S_pp^-1 S_pμ.
!> \param qs_env ...
!> \param prim_basis primitive basis of every kind
!> \param contraction C_pμ of every kind, (nsgf primitive basis, nsgf orbital basis, kind)
! **************************************************************************************************
   SUBROUTINE primitive_basis_and_contraction(qs_env, prim_basis, contraction)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(INOUT)                                   :: prim_basis
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: contraction

      INTEGER                                            :: ikind, info, nkind, nsgf_orb, nsgf_prim
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: s_pp
      TYPE(all_potential_type), POINTER                  :: all_potential
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, nkind=nkind, qs_kind_set=qs_kind_set, dft_control=dft_control)

      nsgf_prim = 0
      nsgf_orb = 0
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type="ORB", &
                          all_potential=all_potential)
         IF (.NOT. ASSOCIATED(all_potential)) THEN
            CPABORT("X2C needs an all-electron potential (POTENTIAL ALL) for every atom")
         END IF
         NULLIFY (prim_basis(ikind)%gto_basis_set)
         CALL create_primitive_basis_set(orb_basis, prim_basis(ikind)%gto_basis_set)
         CALL init_interaction_radii_orb_basis(prim_basis(ikind)%gto_basis_set, &
                                               dft_control%qs_control%eps_pgf_orb)
         nsgf_prim = MAX(nsgf_prim, prim_basis(ikind)%gto_basis_set%nsgf)
         nsgf_orb = MAX(nsgf_orb, orb_basis%nsgf)
      END DO

      ALLOCATE (contraction(nsgf_prim, nsgf_orb, nkind))
      contraction(:, :, :) = 0.0_dp
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type="ORB")
         nsgf_prim = prim_basis(ikind)%gto_basis_set%nsgf
         nsgf_orb = orb_basis%nsgf
         ALLOCATE (s_pp(nsgf_prim, nsgf_prim))
         CALL one_centre_overlap(prim_basis(ikind)%gto_basis_set, prim_basis(ikind)%gto_basis_set, &
                                 s_pp)
         CALL one_centre_overlap(prim_basis(ikind)%gto_basis_set, orb_basis, &
                                 contraction(1:nsgf_prim, 1:nsgf_orb, ikind))
         ! C = S_pp^-1 S_pμ (Cholesky)
         CALL dposv('U', nsgf_prim, nsgf_orb, s_pp, nsgf_prim, contraction(:, :, ikind), &
                    SIZE(contraction, 1), info)
         IF (info /= 0) THEN
            CPABORT("X2C: overlap of the primitive Gaussians is not positive definite")
         END IF
         DEALLOCATE (s_pp)
      END DO

   END SUBROUTINE primitive_basis_and_contraction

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
         ncoa = basis_a%npgf(iset)*(ncoset(basis_a%lmax(iset)) - ncoset(basis_a%lmin(iset) - 1))
         sgfa = basis_a%first_sgf(1, iset)
         DO jset = 1, basis_b%nset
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
!> \brief K-points of the X2C decoupling: full Monkhorst-Pack mesh N_i = 2 max|R_i| + 1 without
!>        symmetry (it covers all cells R of the neighbor list exactly once) and one full matrix of
!>        the primitive Gaussians per group-local k-point. The k-point groups are as small as the
!>        memory allows, so that the many small eigenvalue problems run in parallel and the time
!>        drops with the number of nodes. Every group holds a copy of S, T, V, W of all cells R
!>        (n_R elements each, both triangles) and about 32 complex n x n matrices for the
!>        decoupling (n primitive Gaussians in the cell); per MPI rank this is at most
!>        decoupling_memory_per_rank bytes.
!> \param qs_env ...
!> \param sab_nl ...
!> \param prim_basis ...
!> \param x2c_kpoints k-points of the decoupling
!> \param nimg number of cells R of the neighbor list
! **************************************************************************************************
   SUBROUTINE create_x2c_kpoints(qs_env, sab_nl, prim_basis, x2c_kpoints, nimg)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: prim_basis
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(OUT)                               :: nimg

      INTEGER                                            :: group_size, iatom, ikind, jatom, jkind, &
                                                            natom, npe, nprim, unit_nr
      INTEGER, DIMENSION(3)                              :: cell, max_cell
      REAL(KIND=dp)                                      :: memory_per_group, n_elements_rs
      TYPE(cell_type), POINTER                           :: cell_ptr
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(kpoint_type), POINTER                         :: scf_kpoints
      TYPE(mo_set_type), DIMENSION(1)                    :: mos_prim
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL get_qs_env(qs_env, natom=natom, particle_set=particle_set, cell=cell_ptr, &
                      para_env=para_env, blacs_env=blacs_env, kpoints=scf_kpoints)

      ! largest cell R and number of matrix elements n_R of all cells R of the neighbor list
      max_cell(:) = 0
      n_elements_rs = 0.0_dp
      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom, cell=cell)
         max_cell(:) = MAX(max_cell(:), ABS(cell(:)))
         ikind = particle_set(iatom)%atomic_kind%kind_number
         jkind = particle_set(jatom)%atomic_kind%kind_number
         n_elements_rs = n_elements_rs + 2.0_dp*REAL(prim_basis(ikind)%gto_basis_set%nsgf, dp)* &
                         REAL(prim_basis(jkind)%gto_basis_set%nsgf, dp)
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)
      CALL para_env%max(max_cell)
      CALL para_env%sum(n_elements_rs)

      CALL kpoint_create(x2c_kpoints)
      x2c_kpoints%kp_scheme = "MONKHORST-PACK"
      x2c_kpoints%nkp_grid(:) = 2*max_cell(:) + 1
      x2c_kpoints%full_grid = .TRUE.
      x2c_kpoints%rskp_transform = scf_kpoints%rskp_transform
      CALL kpoint_initialize(x2c_kpoints, particle_set, cell_ptr)

      nprim = 0
      DO iatom = 1, natom
         nprim = nprim + prim_basis(particle_set(iatom)%atomic_kind%kind_number)%gto_basis_set%nsgf
      END DO

      ! smallest k-point group that divides the MPI ranks, gives every group at least one k-point
      ! and keeps the memory per rank, 4 n_R real and 32 n^2 complex numbers per group, below
      ! decoupling_memory_per_rank
      npe = para_env%num_pe
      memory_per_group = 4.0_dp*8.0_dp*n_elements_rs + 32.0_dp*16.0_dp*REAL(nprim, dp)**2
      DO group_size = 1, npe
         IF (MOD(npe, group_size) /= 0) CYCLE
         IF (npe/group_size > x2c_kpoints%nkp) CYCLE
         IF (memory_per_group/REAL(group_size, dp) <= decoupling_memory_per_rank) EXIT
      END DO
      x2c_kpoints%parallel_group_size = MIN(group_size, npe)
      CALL kpoint_env_initialize(x2c_kpoints, para_env, blacs_env)
      unit_nr = cp_logger_get_default_io_unit()
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T71,I10)') "X2C| Number of k-points of the decoupling", &
            x2c_kpoints%nkp, "X2C| MPI ranks per k-point group of the decoupling", &
            x2c_kpoints%parallel_group_size
      END IF

      ! complex matrices of the primitive Gaussians in the k-point groups (kp_env(:)%pmat)
      CALL allocate_mo_set(mos_prim(1), nao=nprim, nmo=1, nelectron=0, n_el_f=0.0_dp, &
                           maxocc=1.0_dp, flexible_electron_count=0.0_dp)
      CALL kpoint_initialize_mos(x2c_kpoints, mos_prim)
      CALL deallocate_mo_set(mos_prim(1))

      CALL kpoint_init_cell_index(x2c_kpoints, sab_nl, para_env, nimg)

   END SUBROUTINE create_x2c_kpoints

! **************************************************************************************************
!> \brief DBCSR matrices of the primitive Gaussians with the blocks of the orbital neighbor list,
!>        set to zero.
!> \param qs_env ...
!> \param sab_nl ...
!> \param prim_basis ...
!> \param nmatrix number of matrices per cell R
!> \param nimg number of cells R
!> \param matrices (nmatrix, nimg)
! **************************************************************************************************
   SUBROUTINE create_primitive_matrices(qs_env, sab_nl, prim_basis, nmatrix, nimg, matrices)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: prim_basis
      INTEGER, INTENT(IN)                                :: nmatrix, nimg
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrices

      INTEGER                                            :: iatom, ikind, imatrix, img, natom
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: nsgf_prim
      TYPE(dbcsr_distribution_type), POINTER             :: dbcsr_dist
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL get_qs_env(qs_env, natom=natom, particle_set=particle_set, dbcsr_dist=dbcsr_dist)

      ALLOCATE (nsgf_prim(natom))
      DO iatom = 1, natom
         ikind = particle_set(iatom)%atomic_kind%kind_number
         nsgf_prim(iatom) = prim_basis(ikind)%gto_basis_set%nsgf
      END DO

      NULLIFY (matrices)
      CALL dbcsr_allocate_matrix_set(matrices, nmatrix, nimg)
      DO img = 1, nimg
         DO imatrix = 1, nmatrix
            ALLOCATE (matrices(imatrix, img)%matrix)
            CALL dbcsr_create(matrices(imatrix, img)%matrix, "X2C primitive Gaussians", &
                              dbcsr_dist, dbcsr_type_symmetric, nsgf_prim, nsgf_prim)
            CALL cp_dbcsr_alloc_block_from_nbl(matrices(imatrix, img)%matrix, sab_nl)
            CALL dbcsr_set(matrices(imatrix, img)%matrix, 0.0_dp)
         END DO
      END DO
      DEALLOCATE (nsgf_prim)

   END SUBROUTINE create_primitive_matrices

! **************************************************************************************************
!> \brief S_pq(R), T_pq(R), V_pq(R), W_pq(R), D_pq(R) of the primitive Gaussians for the atom pairs
!>        of the neighbor list, V of the screened nuclei Σ_A -Z_A erfc(α r_A)/r_A,
!>        W_pq = <∇χ_p|V|∇χ_q>; blocks stored as for the kinetic energy (build_kinetic_matrix).
!>        The atom pairs (A, B, R) are divided over all MPI ranks, not only over the owners of
!>        the blocks (a cell with few atoms has few blocks but many cells R); every block is
!>        then sent to the rank that owns it.
!> \param qs_env ...
!> \param sab_nl ...
!> \param prim_basis ...
!> \param x2c_kpoints cells R of the images; not associated: Γ point, all R summed in one image
!> \param nimg number of cells R
!> \param primitive_rs S, T, V, W, D for every cell R
! **************************************************************************************************
   SUBROUTINE primitive_matrices_real_space(qs_env, sab_nl, prim_basis, x2c_kpoints, nimg, &
                                            primitive_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: prim_basis
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'primitive_matrices_real_space'

      INTEGER :: handle, iatom, icol, ikind, imatrix, img, imy, ipair_cell, irow, iset, iset_jset, &
         jatom, jkind, jset, katom, kkind, ldai, maxl, maxpgf, mepos, natom, ncoa, ncob, nkind, &
         nmy_pair_cell, npair_cell, nsa, nsb, nset_max, nthread, owner, pos_int, pos_real
      INTEGER, ALLOCATABLE, DIMENSION(:) :: my_owner, my_pos_int, my_pos_real, recv_count_int, &
         recv_count_real, recv_displ_int, recv_displ_real, recv_int, send_count_int, &
         send_count_real, send_displ_int, send_displ_real, send_int
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: pair_atoms_cell
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: c2, charge_cell, dab, dac, dbc, subcells
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ff, nucleus_radius, orb_radius, &
                                                            recv_real, send_real, zeff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: pair_rab, pair_radius, pvp_work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dar, kab, pab, pair_block, sab, sabc, &
                                                            vab, verf, vnab, vnuc
      REAL(KIND=dp), DIMENSION(3)                        :: rab, rac, rbc
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(all_potential_type), POINTER                  :: all_potential
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell_ptr
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b, orb_basis
      TYPE(local_atoms_type), ALLOCATABLE, DIMENSION(:)  :: atom2d
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nucleus_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sac_x2c
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, natom=natom, nkind=nkind, qs_kind_set=qs_kind_set, &
                      particle_set=particle_set, atomic_kind_set=atomic_kind_set, cell=cell_ptr, &
                      dft_control=dft_control, para_env=para_env)

      CALL atom_pairs_and_cells_on_all_ranks(sab_nl, para_env, pair_atoms_cell, pair_rab)
      npair_cell = SIZE(pair_rab, 2)

      ! neighbor list of the orbital basis and the screened nuclei, with all atoms A on every rank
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

      maxl = 0
      maxpgf = 0
      nset_max = 0
      DO ikind = 1, nkind
         maxl = MAX(maxl, MAXVAL(prim_basis(ikind)%gto_basis_set%lmax))
         maxpgf = MAX(maxpgf, MAXVAL(prim_basis(ikind)%gto_basis_set%npgf))
         nset_max = MAX(nset_max, prim_basis(ikind)%gto_basis_set%nset)
      END DO
      ! W = <∇χ_p|V|∇χ_q> needs angular momenta up to l + 1
      CALL init_orbital_pointers(maxl + 2)
      ldai = ncoset(maxl + 1)
      c2 = c_light_au**2

      ! the pairs ipair_cell = mepos + 1, mepos + 1 + num_pe, ... of this rank: size of every
      ! block and the rank that owns it; position of every block in the send buffers
      nmy_pair_cell = 0
      IF (npair_cell > para_env%mepos) THEN
         nmy_pair_cell = (npair_cell - para_env%mepos - 1)/para_env%num_pe + 1
      END IF
      ALLOCATE (send_count_int(0:para_env%num_pe - 1), send_count_real(0:para_env%num_pe - 1), &
                my_owner(nmy_pair_cell), my_pos_int(nmy_pair_cell), my_pos_real(nmy_pair_cell))
      send_count_int(:) = 0
      send_count_real(:) = 0
      DO imy = 1, nmy_pair_cell
         ipair_cell = para_env%mepos + 1 + (imy - 1)*para_env%num_pe
         iatom = pair_atoms_cell(1, ipair_cell)
         jatom = pair_atoms_cell(2, ipair_cell)
         CALL dbcsr_get_stored_coordinates(primitive_rs(1, 1)%matrix, MIN(iatom, jatom), &
                                           MAX(iatom, jatom), my_owner(imy))
         nsa = prim_basis(particle_set(iatom)%atomic_kind%kind_number)%gto_basis_set%nsgf
         nsb = prim_basis(particle_set(jatom)%atomic_kind%kind_number)%gto_basis_set%nsgf
         my_pos_int(imy) = send_count_int(my_owner(imy))
         my_pos_real(imy) = send_count_real(my_owner(imy))
         send_count_int(my_owner(imy)) = send_count_int(my_owner(imy)) + 3
         send_count_real(my_owner(imy)) = send_count_real(my_owner(imy)) + &
                                          n_primitive_matrices*nsa*nsb
      END DO
      ALLOCATE (send_displ_int(0:para_env%num_pe - 1), send_displ_real(0:para_env%num_pe - 1), &
                send_int(SUM(send_count_int)), send_real(SUM(send_count_real)))
      send_displ_int(0) = 0
      send_displ_real(0) = 0
      DO owner = 1, para_env%num_pe - 1
         send_displ_int(owner) = send_displ_int(owner - 1) + send_count_int(owner - 1)
         send_displ_real(owner) = send_displ_real(owner - 1) + send_count_real(owner - 1)
      END DO
      DO imy = 1, nmy_pair_cell
         my_pos_int(imy) = my_pos_int(imy) + send_displ_int(my_owner(imy))
         my_pos_real(imy) = my_pos_real(imy) + send_displ_real(my_owner(imy))
      END DO

      nthread = 1
!$    nthread = omp_get_max_threads()
      CALL neighbor_list_iterator_create(nucleus_iterator, sac_x2c, search=.TRUE., nthread=nthread)

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(nmy_pair_cell, para_env, pair_atoms_cell, pair_rab, particle_set, prim_basis, nkind, &
!$OMP        nucleus_iterator, nucleus_radius, zeff, c2, maxl, maxpgf, nset_max, ldai, ncoset, &
!$OMP        x2c_kpoints, my_pos_int, my_pos_real, send_int, send_real) &
!$OMP PRIVATE(imy, ipair_cell, iatom, jatom, ikind, jkind, rab, basis_a, basis_b, dab, iset, jset, &
!$OMP         ncoa, ncob, iset_jset, kkind, katom, rac, dac, rbc, dbc, nsa, nsb, img, irow, icol, &
!$OMP         imatrix, pos_int, pos_real, mepos, sab, kab, vab, vnab, pab, dar, sabc, pvp_work, &
!$OMP         verf, vnuc, ff, pair_block)
      mepos = 0
!$    mepos = omp_get_thread_num()
      ALLOCATE (sab(maxpgf*ncoset(maxl), maxpgf*ncoset(maxl), nset_max**2), &
                kab(maxpgf*ncoset(maxl), maxpgf*ncoset(maxl), nset_max**2), &
                vab(maxpgf*ncoset(maxl), maxpgf*ncoset(maxl), nset_max**2), &
                vnab(maxpgf*ncoset(maxl), maxpgf*ncoset(maxl), nset_max**2), &
                pab(maxpgf*ncoset(maxl), maxpgf*ncoset(maxl), nset_max**2), &
                dar(maxpgf*ncoset(maxl), maxpgf*ncoset(maxl), nset_max**2), &
                sabc(maxpgf*ncoset(maxl), maxpgf*ncoset(maxl), 1), &
                pvp_work(ncoset(maxl), ncoset(maxl)), &
                verf(ldai, ldai, 2*maxl + 3), vnuc(ldai, ldai, 2*maxl + 3), ff(0:2*maxl + 3), &
                pair_block(nset_max*maxpgf*(maxl + 1)**2, nset_max*maxpgf*(maxl + 1)**2, &
                           n_primitive_matrices))

!$OMP DO SCHEDULE(DYNAMIC)
      DO imy = 1, nmy_pair_cell
         ipair_cell = para_env%mepos + 1 + (imy - 1)*para_env%num_pe
         iatom = pair_atoms_cell(1, ipair_cell)
         jatom = pair_atoms_cell(2, ipair_cell)
         ikind = particle_set(iatom)%atomic_kind%kind_number
         jkind = particle_set(jatom)%atomic_kind%kind_number
         rab(:) = pair_rab(:, ipair_cell)
         basis_a => prim_basis(ikind)%gto_basis_set
         basis_b => prim_basis(jkind)%gto_basis_set
         dab = NORM2(rab)

         ! overlap and kinetic energy
         DO iset = 1, basis_a%nset
            ncoa = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset))
            DO jset = 1, basis_b%nset
               ncob = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset))
               iset_jset = jset + (iset - 1)*nset_max
               sab(1:ncoa, 1:ncob, iset_jset) = 0.0_dp
               kab(1:ncoa, 1:ncob, iset_jset) = 0.0_dp
               vab(1:ncoa, 1:ncob, iset_jset) = 0.0_dp
               vnab(1:ncoa, 1:ncob, iset_jset) = 0.0_dp
               pab(1:ncoa, 1:ncob, iset_jset) = 0.0_dp
               dar(1:ncoa, 1:ncob, iset_jset) = 0.0_dp
               CALL overlap_ab(basis_a%lmax(iset), basis_a%lmin(iset), basis_a%npgf(iset), &
                               basis_a%pgf_radius(:, iset), basis_a%zet(:, iset), &
                               basis_b%lmax(jset), basis_b%lmin(jset), basis_b%npgf(jset), &
                               basis_b%pgf_radius(:, jset), basis_b%zet(:, jset), &
                               rab, sab=sab(:, :, iset_jset))
               CALL kinetic(basis_a%lmax(iset), basis_a%lmin(iset), basis_a%npgf(iset), &
                            basis_a%pgf_radius(:, iset), basis_a%zet(:, iset), &
                            basis_b%lmax(jset), basis_b%lmin(jset), basis_b%npgf(jset), &
                            basis_b%pgf_radius(:, jset), basis_b%zet(:, jset), &
                            rab, kab=kab(:, :, iset_jset))
            END DO
         END DO

         ! nuclear attraction V and W = <∇χ_p|V|∇χ_q> of all screened nuclei C
         DO kkind = 1, nkind
            CALL nl_set_sub_iterator(nucleus_iterator, ikind, kkind, iatom, mepos=mepos)
            DO WHILE (nl_sub_iterate(nucleus_iterator, mepos=mepos) == 0)
               CALL get_iterator_info(nucleus_iterator, jatom=katom, r=rac, mepos=mepos)
               dac = NORM2(rac)
               rbc(:) = rac(:) - rab(:)
               dbc = NORM2(rbc)
               DO iset = 1, basis_a%nset
                  DO jset = 1, basis_b%nset
                     iset_jset = jset + (iset - 1)*nset_max
                     CALL verfc(basis_a%lmax(iset), basis_a%npgf(iset), basis_a%zet(:, iset), &
                                basis_a%pgf_radius(:, iset), basis_a%lmin(iset), &
                                basis_b%lmax(jset), basis_b%npgf(jset), basis_b%zet(:, jset), &
                                basis_b%pgf_radius(:, jset), basis_b%lmin(jset), &
                                screening_exponent, nucleus_radius(kkind), zeff(kkind), &
                                zeff(kkind)*(screening_exponent/pi)**1.5_dp, &
                                rab, dab**2, rac, dac**2, dbc**2, vab(:, :, iset_jset), verf, &
                                vnuc, ff, vnabc=vnab(:, :, iset_jset), &
                                pVp_sum=pab(:, :, iset_jset), pVp=pvp_work, dkh_erfc=.TRUE.)
                     CALL overlap3(basis_a%lmax(iset), basis_a%npgf(iset), basis_a%zet(:, iset), &
                                   basis_a%pgf_radius(:, iset), basis_a%lmin(iset), &
                                   basis_b%lmax(jset), basis_b%npgf(jset), basis_b%zet(:, jset), &
                                   basis_b%pgf_radius(:, jset), basis_b%lmin(jset), &
                                   0, 1, [screening_exponent], [nucleus_radius(kkind)], 0, &
                                   rab, dab, rac, dac, rbc, dbc, sabc)
                     ncoa = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset))
                     ncob = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset))
                     dar(1:ncoa, 1:ncob, iset_jset) = dar(1:ncoa, 1:ncob, iset_jset) + &
                                                      pi/(2.0_dp*c2)*zeff(kkind)* &
                                                      (screening_exponent/pi)**1.5_dp* &
                                                      sabc(1:ncoa, 1:ncob, 1)
                  END DO
               END DO
            END DO
         END DO

         ! spherical primitive functions of the atom pair
         nsa = basis_a%nsgf
         nsb = basis_b%nsgf
         vab(:, :, :) = vab(:, :, :) + vnab(:, :, :)
         CALL contract_to_spherical(basis_a, basis_b, nset_max, sab, .TRUE., &
                                    pair_block(1:nsa, 1:nsb, 1))
         CALL contract_to_spherical(basis_a, basis_b, nset_max, kab, .TRUE., &
                                    pair_block(1:nsa, 1:nsb, 2))
         CALL contract_to_spherical(basis_a, basis_b, nset_max, vab, .FALSE., &
                                    pair_block(1:nsa, 1:nsb, 3))
         CALL contract_to_spherical(basis_a, basis_b, nset_max, pab, .FALSE., &
                                    pair_block(1:nsa, 1:nsb, 4))
         CALL contract_to_spherical(basis_a, basis_b, nset_max, dar, .FALSE., &
                                    pair_block(1:nsa, 1:nsb, darwin_row))

         ! block (min(iatom, jatom), max(iatom, jatom)) of cell R, as in build_kinetic_matrix
         img = 1
         IF (ASSOCIATED(x2c_kpoints)) THEN
            img = x2c_kpoints%cell_to_index(pair_atoms_cell(3, ipair_cell), &
                                            pair_atoms_cell(4, ipair_cell), &
                                            pair_atoms_cell(5, ipair_cell))
         END IF
         irow = MIN(iatom, jatom)
         icol = MAX(iatom, jatom)
         pos_int = my_pos_int(imy)
         send_int(pos_int + 1:pos_int + 3) = [irow, icol, img]
         pos_real = my_pos_real(imy)
         DO imatrix = 1, n_primitive_matrices
            IF (iatom <= jatom) THEN
               send_real(pos_real + 1:pos_real + nsa*nsb) = &
                  RESHAPE(pair_block(1:nsa, 1:nsb, imatrix), [nsa*nsb])
            ELSE
               send_real(pos_real + 1:pos_real + nsa*nsb) = &
                  RESHAPE(TRANSPOSE(pair_block(1:nsa, 1:nsb, imatrix)), [nsa*nsb])
            END IF
            pos_real = pos_real + nsa*nsb
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (sab, kab, vab, vnab, pab, dar, sabc, pvp_work, verf, vnuc, ff, pair_block)
!$OMP END PARALLEL
      CALL neighbor_list_iterator_release(nucleus_iterator)
      CALL release_neighbor_list_sets(sac_x2c)

      ! every block to the rank that owns it
      ALLOCATE (recv_count_int(0:para_env%num_pe - 1), recv_count_real(0:para_env%num_pe - 1), &
                recv_displ_int(0:para_env%num_pe - 1), recv_displ_real(0:para_env%num_pe - 1))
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
      pos_real = 0
      DO pos_int = 0, SIZE(recv_int) - 3, 3
         irow = recv_int(pos_int + 1)
         icol = recv_int(pos_int + 2)
         img = recv_int(pos_int + 3)
         nsa = prim_basis(particle_set(irow)%atomic_kind%kind_number)%gto_basis_set%nsgf
         nsb = prim_basis(particle_set(icol)%atomic_kind%kind_number)%gto_basis_set%nsgf
         DO imatrix = 1, n_primitive_matrices
            CALL dbcsr_get_block_p(matrix=primitive_rs(imatrix, img)%matrix, row=irow, col=icol, &
                                   block=block, found=found)
            CPASSERT(found)
            block(:, :) = block(:, :) + &
                          RESHAPE(recv_real(pos_real + 1:pos_real + nsa*nsb), [nsa, nsb])
            pos_real = pos_real + nsa*nsb
         END DO
      END DO

      ! 3d-periodic cell: the electrostatics of CP2K neutralises the nuclear charges with a uniform
      ! background, so the mean smooth nuclear charge Σ_A Z_A/Ω gives no Darwin term:
      !
      !      D_pq(R) -> D_pq(R) - π/(2c^2) Σ_A Z_A/Ω S_pq(R)
      !
      IF (ALL(cell_ptr%perd == 1)) THEN
         charge_cell = 0.0_dp
         DO iatom = 1, natom
            CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
            charge_cell = charge_cell + zeff(ikind)
         END DO
         DO img = 1, nimg
            CALL dbcsr_add(primitive_rs(darwin_row, img)%matrix, primitive_rs(1, img)%matrix, &
                           1.0_dp, -pi/(2.0_dp*c2)*charge_cell/cell_ptr%deth)
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE primitive_matrices_real_space

! **************************************************************************************************
!> \brief All atom pairs (A, B) and cells R of a neighbor list, collected from all MPI ranks.
!> \param sab_nl neighbor list, distributed over the ranks
!> \param para_env ...
!> \param pair_atoms_cell (A, B, R_1, R_2, R_3) of every pair
!> \param pair_rab vector from A to B + R of every pair
! **************************************************************************************************
   SUBROUTINE atom_pairs_and_cells_on_all_ranks(sab_nl, para_env, pair_atoms_cell, pair_rab)
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, ALLOCATABLE, DIMENSION(:, :), INTENT(OUT) :: pair_atoms_cell
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: pair_rab

      INTEGER                                            :: iatom, irank, jatom, nlocal, npair_cell
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: all_int, local_int, rank_count, &
                                                            rank_displ
      INTEGER, DIMENSION(3)                              :: cell
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: all_real, local_real
      REAL(KIND=dp), DIMENSION(3)                        :: rab
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      nlocal = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         nlocal = nlocal + 1
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      ALLOCATE (local_int(5*nlocal), local_real(3*nlocal))
      nlocal = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom, r=rab, cell=cell)
         local_int(5*nlocal + 1:5*nlocal + 5) = [iatom, jatom, cell(1), cell(2), cell(3)]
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

      ALLOCATE (pair_atoms_cell(5, npair_cell), pair_rab(3, npair_cell))
      pair_atoms_cell(:, :) = RESHAPE(all_int, [5, npair_cell])
      pair_rab(:, :) = RESHAPE(all_real, [3, npair_cell])

   END SUBROUTINE atom_pairs_and_cells_on_all_ranks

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
!> \brief Cartesian integrals of all set pairs of two atoms to spherical primitive functions.
!> \param basis_a ...
!> \param basis_b ...
!> \param nset_max ...
!> \param cartesian integrals, third index jset + (iset-1)*nset_max
!> \param compact Cartesian functions only from lmin to lmax of every set (overlap_ab, kinetic);
!>        otherwise all Cartesian functions up to lmax (verfc)
!> \param spherical block of atom pair, nsgf(a) x nsgf(b)
! **************************************************************************************************
   SUBROUTINE contract_to_spherical(basis_a, basis_b, nset_max, cartesian, compact, spherical)
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      INTEGER, INTENT(IN)                                :: nset_max
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: cartesian
      LOGICAL, INTENT(IN)                                :: compact
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: spherical

      INTEGER                                            :: iset, jset, ncoa, ncob, nsa, nsb, sgfa, &
                                                            sgfb
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: coef_a, coef_b

      IF (compact) THEN
         coef_a => basis_a%scon
         coef_b => basis_b%scon
      ELSE
         coef_a => basis_a%sphi
         coef_b => basis_b%sphi
      END IF
      DO iset = 1, basis_a%nset
         ncoa = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset))
         IF (compact) ncoa = ncoa - basis_a%npgf(iset)*ncoset(basis_a%lmin(iset) - 1)
         sgfa = basis_a%first_sgf(1, iset)
         nsa = basis_a%nsgf_set(iset)
         DO jset = 1, basis_b%nset
            ncob = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset))
            IF (compact) ncob = ncob - basis_b%npgf(jset)*ncoset(basis_b%lmin(jset) - 1)
            sgfb = basis_b%first_sgf(1, jset)
            nsb = basis_b%nsgf_set(jset)
            spherical(sgfa:sgfa + nsa - 1, sgfb:sgfb + nsb - 1) = &
               MATMUL(TRANSPOSE(coef_a(1:ncoa, sgfa:sgfa + nsa - 1)), &
                      MATMUL(cartesian(1:ncoa, 1:ncob, jset + (iset - 1)*nset_max), &
                             coef_b(1:ncob, sgfb:sgfb + nsb - 1)))
         END DO
      END DO

   END SUBROUTINE contract_to_spherical

! **************************************************************************************************
!> \brief Γ point: Δh_pq = [h^X2C - T - V]_pq of the matrices summed over all cells R, full
!>        matrices distributed over all MPI ranks.
!> \param qs_env ...
!> \param primitive_rs S, T, V, W of the primitive Gaussians (one image)
!> \param correction_rs Δh_pq (one image)
! **************************************************************************************************
   SUBROUTINE x2c_correction_gamma(qs_env, primitive_rs, correction_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs, correction_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_gamma'

      INTEGER                                            :: handle, imatrix, nprim
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type)                                  :: correction_k
      TYPE(cp_cfm_type), DIMENSION(4)                    :: operator_k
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

      CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                               correction_k)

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
!>        k-point group, then Δh_pq(R) = Σ_k w_k e^(-ik·R) Δh_pq(k).
!> \param qs_env ...
!> \param x2c_kpoints ...
!> \param sab_nl ...
!> \param primitive_rs S, T, V, W of the primitive Gaussians for every cell R
!> \param correction_rs Δh_pq(R)
! **************************************************************************************************
   SUBROUTINE x2c_correction_kpoints(qs_env, x2c_kpoints, sab_nl, primitive_rs, correction_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs, correction_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_kpoints'

      INTEGER                                            :: handle, ik, ikp, imatrix, kplocal, &
                                                            nprim, unit_nr
      REAL(KIND=dp)                                      :: t1
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type)                                  :: correction_k
      TYPE(cp_cfm_type), DIMENSION(4)                    :: operator_k
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct, fm_struct_all
      TYPE(cp_fm_type), DIMENSION(2)                     :: fmwork
      TYPE(dbcsr_type), POINTER                          :: tempmat
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(rskp_prepared_transform_type)                 :: transform

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)
      unit_nr = cp_logger_get_default_io_unit()
      kplocal = x2c_kpoints%kp_range(2) - x2c_kpoints%kp_range(1) + 1
      fm_struct => x2c_kpoints%kp_env(1)%pmat(1, 1)%matrix_struct

      ! S_pq(k), T_pq(k), V_pq(k), W_pq(k) = Σ_R e^(ik·R) X_pq(R) in the k-point groups
      CALL rskp_transform_prepare(transform, primitive_rs, [1, 2, 3, 4], sab_nl, &
                                  x2c_kpoints%cell_to_index, fm_struct, para_env, &
                                  x2c_kpoints%para_env_kp, x2c_kpoints%para_env_inter_kp, &
                                  x2c_kpoints%rskp_transform, &
                                  x2c_kpoints%xkp, x2c_kpoints%nkp_grid, x2c_kpoints%kp_dist)
      DO imatrix = 1, 4
         CALL cp_cfm_create(operator_k(imatrix), fm_struct)
      END DO
      CALL cp_cfm_create(correction_k, fm_struct)

      DO ikp = 1, kplocal
         t1 = m_walltime()
         ik = x2c_kpoints%kp_range(1) + ikp - 1
         DO imatrix = 1, 4
            CALL rskp_transform_evaluate(transform, imatrix, ik, x2c_kpoints%xkp, &
                                         cfm=operator_k(imatrix))
         END DO
         CALL x2c_correction_at_k(operator_k(1), operator_k(2), operator_k(3), operator_k(4), &
                                  correction_k)
         kp => x2c_kpoints%kp_env(ikp)
         CALL cp_cfm_to_fm(correction_k, kp%pmat(1, 1), kp%pmat(2, 1))
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T41,I8,A,I8,T64,A,F9.1)') &
            "X2C| Decoupling at k-point", ik, " of", x2c_kpoints%nkp, "Time [s]", m_walltime() - t1
      END DO
      CALL rskp_transform_release(transform)
      DO imatrix = 1, 4
         CALL cp_cfm_release(operator_k(imatrix))
      END DO
      CALL cp_cfm_release(correction_k)

      ! Δh_pq(R) = Σ_k w_k e^(-ik·R) Δh_pq(k)
      CALL dbcsr_get_info(primitive_rs(1, 1)%matrix, nfullrows_total=nprim)
      NULLIFY (fm_struct_all)
      CALL cp_fm_struct_create(fm_struct_all, para_env=para_env, context=blacs_env, &
                               nrow_global=nprim, ncol_global=nprim)
      CALL cp_fm_create(fmwork(1), fm_struct_all)
      CALL cp_fm_create(fmwork(2), fm_struct_all)
      tempmat => correction_rs(1, 1)%matrix
      CALL kpoint_density_transform(x2c_kpoints, correction_rs, .FALSE., tempmat, sab_nl, fmwork)
      CALL cp_fm_release(fmwork(1))
      CALL cp_fm_release(fmwork(2))
      CALL cp_fm_struct_release(fm_struct_all)

      CALL timestop(handle)

   END SUBROUTINE x2c_correction_kpoints

! **************************************************************************************************
!> \brief Spin-free X2C at one k-point, full matrices of one k-point group:
!>
!>          [ V        T       ] [C_L]   [ S   0        ] [C_L]
!>          [ T   W/(4c^2) - T ] [C_S] = [ 0   T/(2c^2) ] [C_S] ε,
!>
!>          h^X2C = A ε_+ A^†,   A = S C_L (C_L^† S C_L)^(-1/2),
!>
!>        C_L, ε_+: large components and energies of the positive-energy solutions
!>        (renormalisation as in PySCF, x2c._x2c1e_get_hcore). Returns h^X2C - T - V.
!> \param s S_pq(k)
!> \param t T_pq(k)
!> \param v V_pq(k)
!> \param w W_pq(k)
!> \param correction h^X2C_pq(k) - T_pq(k) - V_pq(k)
! **************************************************************************************************
   SUBROUTINE x2c_correction_at_k(s, t, v, w, correction)
      TYPE(cp_cfm_type), INTENT(IN)                      :: s, t, v, w
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: correction

      CHARACTER(LEN=*), PARAMETER :: routineN = 'x2c_correction_at_k'
      COMPLEX(KIND=dp), PARAMETER                        :: z_one = (1.0_dp, 0.0_dp), &
                                                            z_zero = (0.0_dp, 0.0_dp)

      INTEGER                                            :: handle, n, n_dependent
      REAL(KIND=dp)                                      :: c2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: energies
      TYPE(cp_cfm_type)                                  :: a, dirac, eigenvectors, metric, &
                                                            metric_c_l, work, work_n
      TYPE(cp_fm_struct_type), POINTER                   :: struct_2n, struct_n

      CALL timeset(routineN, handle)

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
      CALL copy_cfm_to_block(v, dirac, 1, 1)
      CALL copy_cfm_to_block(t, dirac, 1, n + 1)
      CALL copy_cfm_to_block(t, dirac, n + 1, 1)
      CALL cp_cfm_to_cfm(w, work_n)
      CALL cp_cfm_scale_and_add(CMPLX(1.0_dp/(4.0_dp*c2), 0.0_dp, KIND=dp), work_n, -z_one, t)
      CALL copy_cfm_to_block(work_n, dirac, n + 1, n + 1)
      CALL copy_cfm_to_block(s, metric, 1, 1)
      CALL cp_cfm_to_cfm(t, work_n)
      CALL cp_cfm_scale_and_add(CMPLX(1.0_dp/(2.0_dp*c2), 0.0_dp, KIND=dp), work_n)
      CALL copy_cfm_to_block(work_n, metric, n + 1, n + 1)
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

      CALL cp_cfm_release(dirac)
      CALL cp_cfm_release(metric)
      CALL cp_cfm_release(eigenvectors)
      CALL cp_cfm_release(work)
      CALL cp_cfm_release(work_n)
      CALL cp_cfm_release(metric_c_l)
      CALL cp_cfm_release(a)
      CALL cp_fm_struct_release(struct_2n)

      CALL timestop(handle)

   END SUBROUTINE x2c_correction_at_k

! **************************************************************************************************
!> \brief Copies a complex matrix into the block of a larger complex matrix that starts at row
!>        first_row and column first_col (same BLACS context).
!> \param source ...
!> \param destination ...
!> \param first_row ...
!> \param first_col ...
! **************************************************************************************************
   SUBROUTINE copy_cfm_to_block(source, destination, first_row, first_col)
      TYPE(cp_cfm_type), INTENT(IN)                      :: source, destination
      INTEGER, INTENT(IN)                                :: first_row, first_col

      INTEGER                                            :: ncol, nrow
      TYPE(cp_fm_type)                                   :: destination_im, destination_re, &
                                                            source_im, source_re

      CALL cp_cfm_get_info(source, nrow_global=nrow, ncol_global=ncol)
      CALL cp_fm_create(source_re, source%matrix_struct)
      CALL cp_fm_create(source_im, source%matrix_struct)
      CALL cp_fm_create(destination_re, destination%matrix_struct)
      CALL cp_fm_create(destination_im, destination%matrix_struct)
      CALL cp_cfm_to_fm(source, source_re, source_im)
      CALL cp_cfm_to_fm(destination, destination_re, destination_im)
      CALL cp_fm_to_fm_submat_general(source_re, destination_re, nrow, ncol, 1, 1, first_row, &
                                      first_col, source%matrix_struct%context)
      CALL cp_fm_to_fm_submat_general(source_im, destination_im, nrow, ncol, 1, 1, first_row, &
                                      first_col, source%matrix_struct%context)
      CALL cp_fm_to_cfm(destination_re, destination_im, destination)
      CALL cp_fm_release(source_re)
      CALL cp_fm_release(source_im)
      CALL cp_fm_release(destination_re)
      CALL cp_fm_release(destination_im)

   END SUBROUTINE copy_cfm_to_block

! **************************************************************************************************
!> \brief T_μν(R) += Σ_pq C_pμ [Δh_pq(R) + D_pq(R)] C_qν for every block of the kinetic energy
!>        matrix; C is block diagonal in the atoms, so every DBCSR block is contracted on its own.
!> \param qs_env ...
!> \param matrix_t ...
!> \param nimages ...
!> \param cell_to_index ...
!> \param x2c_kpoints cells R of the primitive matrices (not associated: Γ point)
!> \param nimg number of cells R of the primitive matrices
!> \param contraction C_pμ of every kind
!> \param primitive_rs S, T, V, W, D of the primitive Gaussians
!> \param correction_rs Δh_pq(R)
! **************************************************************************************************
   SUBROUTINE add_correction_to_kinetic_matrix(qs_env, matrix_t, nimages, cell_to_index, &
                                               x2c_kpoints, nimg, contraction, primitive_rs, &
                                               correction_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_t
      INTEGER, INTENT(IN)                                :: nimages
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: contraction
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: primitive_rs, correction_rs

      INTEGER                                            :: iatom, ikind, img, img_t, jatom, jkind, &
                                                            nsa, nsb
      INTEGER, DIMENSION(3)                              :: cell
      LOGICAL                                            :: found
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block, block_t
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL get_qs_env(qs_env, particle_set=particle_set)

      DO img = 1, nimg
         CALL dbcsr_add(correction_rs(1, img)%matrix, primitive_rs(darwin_row, img)%matrix, &
                        1.0_dp, 1.0_dp)
         img_t = 1
         IF (nimages > 1) THEN
            cell(:) = x2c_kpoints%index_to_cell(:, img)
            img_t = cell_to_index(cell(1), cell(2), cell(3))
         END IF
         CALL dbcsr_iterator_start(iter, correction_rs(1, img)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, iatom, jatom, block)
            CALL dbcsr_get_block_p(matrix=matrix_t(img_t)%matrix, row=iatom, col=jatom, &
                                   block=block_t, found=found)
            CPASSERT(found)
            ikind = particle_set(iatom)%atomic_kind%kind_number
            jkind = particle_set(jatom)%atomic_kind%kind_number
            nsa = SIZE(block, 1)
            nsb = SIZE(block, 2)
            block_t(:, :) = block_t(:, :) + &
                            MATMUL(TRANSPOSE(contraction(1:nsa, 1:SIZE(block_t, 1), ikind)), &
                                   MATMUL(block, contraction(1:nsb, 1:SIZE(block_t, 2), jkind)))
         END DO
         CALL dbcsr_iterator_stop(iter)
      END DO

   END SUBROUTINE add_correction_to_kinetic_matrix

END MODULE x2c_hamiltonian_correction
