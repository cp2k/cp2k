!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Spin-orbit matrices of the exact two-component (X2C) Hamiltonian for DFT%SOC, also with
!>        k-points.
!>
!>        The spin-dependent part of (σ·p)V(σ·p) = p·Vp + i σ·(pV × p) in the modified Dirac
!>        equation is transformed with the decoupling of the spin-free X2C Hamiltonian (module
!>        x2c_hamiltonian_correction). In the uncontracted primitive Gaussians χ_p of the orbital
!>        basis, the one-electron spin-orbit operator is
!>
!>          h^SO_pq = i/(4c^2) Σ_α σ_α [B^† W^α B]_pq,   α = x, y, z,
!>
!>          W^α_pq = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q>,   B = C_S A^†,
!>
!>        σ_α: Pauli matrices, c: speed of light, ε_αβγ: Levi-Civita symbol, V: attraction of the
!>        screened nuclei as in the spin-free decoupling; W^α is real and antisymmetric. C_S: small
!>        components of the positive-energy solutions of the spin-free modified Dirac equation,
!>        A = S C_L (C_L^† S C_L)^(-1/2) with the overlap S and the large components C_L. B maps
!>        the coefficients of a two-component orbital to those of its small component.
!>
!>        The module returns the real matrices
!>
!>          L^α_μν(R) = f_μν Σ_pq C_pμ L̃^α_pq(R) C_qν,   L̃^α_pq = -[B^† W^α B]_pq/(4c^2),
!>
!>        with ϕ_μ(r) = Σ_p C_pμ χ_p(r) the atomic orbitals and R the cells. Sign and storage are
!>        those of the spin-orbit matrices of the GTH pseudopotentials
!>        (V_SOC_xyz_from_pseudopotential), h^SO = -i Σ_α σ_α L^α, so that soc_total_energy uses
!>        both in the same way.
!>
!>        Two-electron spin-orbit terms: screened-nuclear-spin-orbit factor
!>
!>          f_μν = 1 - sqrt(Q(l_μ)/Z_μ) sqrt(Q(l_ν)/Z_ν),
!>
!>        Z_μ: nuclear charge of the atom of ϕ_μ, l_μ: angular momentum of ϕ_μ, Q(l): screening
!>        charge (function screening_charge). For two functions of the same l on one atom,
!>        f = 1 - Q(l)/Z as in J. C. Boettger, Phys. Rev. B 62, 7809 (2000): the two-electron
!>        spin-orbit matrix element is replaced by that of a point charge -Q(l) at the nucleus,
!>        Q(l) = 0, 2, 10, 28 for l = 0, ..., 3. Not from that paper, but chosen in this module:
!>        the product of square roots for functions of different l or on different atoms,
!>        Q(4) = 60 and Q(5) = 110 (continuing the electron counts of closed shells), Q(5) for
!>        l > 5, and, if Z ≤ Q(l), Q(l') of the largest l' < l with Z > Q(l').
!>
!>        With k-points, L̃^α_pq(k) = -[B^†(k) W^α(k) B(k)]_pq/(4c^2) is computed at every k-point
!>        k of the mesh of the decoupling and transformed back to the cells R. Γ point only: the
!>        matrices are summed over all cells R.
!>
!>        Used by DFT%SOC%METHOD PERTURBATIVE (spin-orbit coupling energy, spinor energies, band
!>        structure). Forces and stress of the spin-orbit coupling energy are not implemented.
!> \par History
!>      12.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE x2c_spin_orbit_matrices
   USE basis_set_types,                 ONLY: deallocate_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_desymmetrize, dbcsr_get_block_p, dbcsr_iterator_blocks_left, &
        dbcsr_iterator_next_block, dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, &
        dbcsr_p_type, dbcsr_set, dbcsr_type_antisymmetric, dbcsr_type_no_symmetry
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE external_potential_types,        ONLY: all_potential_type,&
                                              get_potential
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_release,&
                                              kpoint_type
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE x2c_hamiltonian_correction,      ONLY: create_primitive_matrices,&
                                              create_x2c_kpoints,&
                                              n_primitive_matrices,&
                                              primitive_basis_and_contraction,&
                                              primitive_matrices_real_space,&
                                              x2c_correction_gamma,&
                                              x2c_correction_kpoints
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'x2c_spin_orbit_matrices'

   PUBLIC :: spin_orbit_matrices_from_x2c

CONTAINS

! **************************************************************************************************
!> \brief Spin-orbit matrices L^α_μν(R), α = x, y, z, of the X2C Hamiltonian in the atomic orbitals
!>        ϕ_μ, ϕ_ν for all cells R of the SCF, with the sign and storage of the spin-orbit matrices
!>        of the GTH pseudopotentials (V_SOC_xyz_from_pseudopotential).
!> \param qs_env ...
!> \param soc_matrix_rs L^α_μν(R), (α, cell R of the SCF); allocated here, the caller deallocates
! **************************************************************************************************
   SUBROUTINE spin_orbit_matrices_from_x2c(qs_env, soc_matrix_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: soc_matrix_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'spin_orbit_matrices_from_x2c'

      INTEGER                                            :: handle, ikind, nimages, nimg_prim, nkind
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: contraction
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: correction_rs, no_adjoint_rs, &
                                                            primitive_rs, spin_orbit_rs, w_so_rs
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: prim_basis
      TYPE(kpoint_type), POINTER                         :: kpoints, x2c_kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, nkind=nkind, dft_control=dft_control, sab_orb=sab_orb, &
                      kpoints=kpoints)
      nimages = dft_control%nimages
      NULLIFY (cell_to_index)
      IF (nimages > 1) CALL get_kpoint_info(kpoint=kpoints, cell_to_index=cell_to_index)

      ! 1. uncontracted primitive Gaussians χ_p of every kind and the contraction coefficients
      !
      !      ϕ_μ(r) = Σ_p C_pμ χ_p(r)
      !
      ALLOCATE (prim_basis(nkind))
      CALL primitive_basis_and_contraction(qs_env, prim_basis, contraction)

      ! 2. k-mesh of the decoupling as for the spin-free X2C Hamiltonian; the k-point groups are
      !    as small as for forces, which need a similar number of full matrices per group; Γ point
      !    only: k = 0, cells R summed in one matrix
      !
      NULLIFY (x2c_kpoints)
      nimg_prim = 1
      IF (nimages > 1) CALL create_x2c_kpoints(qs_env, sab_orb, prim_basis, .TRUE., x2c_kpoints, &
                                               nimg_prim)

      ! 3. S_pq(R), T_pq(R), V_pq(R), W_pq(R) of the spin-free decoupling (the Darwin term D_pq(R)
      !    is computed with them and not used here) and, with the same integrals of V,
      !
      !      W^α_pq(R) = Σ_βγ ε_αβγ <∂_β χ_p|V|∂_γ χ_q(R)>,   W^α_qp(-R) = -W^α_pq(R)
      !
      CALL create_primitive_matrices(qs_env, sab_orb, prim_basis, n_primitive_matrices, nimg_prim, &
                                     primitive_rs)
      CALL create_primitive_matrices(qs_env, sab_orb, prim_basis, 3, nimg_prim, w_so_rs, &
                                     dbcsr_type_antisymmetric)
      CALL primitive_matrices_real_space(qs_env, sab_orb, prim_basis, x2c_kpoints, nimg_prim, &
                                         primitive_rs, w_so_rs)

      ! 4. modified Dirac equation at every k-point k of the mesh, B(k) = C_S(k) A^†(k),
      !
      !      L̃^α_pq(k) = -[B^†(k) W^α(k) B(k)]_pq/(4c^2),
      !      L̃^α_pq(R) = Σ_k w_k e^(-ik·R) L̃^α_pq(k),
      !
      !    with the decoupling of the spin-free X2C Hamiltonian, which also gives its correction
      !    h^X2C - T - V (correction_rs, not used here); no forces: no_adjoint_rs is not associated.
      !    L̃^α_qp(-R) = -L̃^α_pq(R): spin_orbit_rs holds the blocks of atoms A ≤ B only, in DBCSR
      !    matrices of symmetric type, and only these blocks are read in step 5
      !
      CALL create_primitive_matrices(qs_env, sab_orb, prim_basis, 3, nimg_prim, spin_orbit_rs)
      CALL create_primitive_matrices(qs_env, sab_orb, prim_basis, 1, nimg_prim, correction_rs)
      NULLIFY (no_adjoint_rs)
      IF (nimages == 1) THEN
         CALL x2c_correction_gamma(qs_env, primitive_rs, correction_rs, no_adjoint_rs, w_so_rs, &
                                   spin_orbit_rs)
      ELSE
         CALL x2c_correction_kpoints(qs_env, x2c_kpoints, sab_orb, primitive_rs, correction_rs, &
                                     no_adjoint_rs, w_so_rs, spin_orbit_rs)
      END IF

      ! 5. contraction to the atomic orbitals and screened-nuclear-spin-orbit factor f_μν
      !
      !      L^α_μν(R) = f_μν Σ_pq C_pμ L̃^α_pq(R) C_qν
      !
      CALL contract_with_screened_nuclear_factor(qs_env, nimages, cell_to_index, x2c_kpoints, &
                                                 nimg_prim, contraction, spin_orbit_rs, &
                                                 soc_matrix_rs)

      CALL dbcsr_deallocate_matrix_set(primitive_rs)
      CALL dbcsr_deallocate_matrix_set(w_so_rs)
      CALL dbcsr_deallocate_matrix_set(spin_orbit_rs)
      CALL dbcsr_deallocate_matrix_set(correction_rs)
      IF (ASSOCIATED(x2c_kpoints)) CALL kpoint_release(x2c_kpoints)
      DO ikind = 1, nkind
         CALL deallocate_gto_basis_set(prim_basis(ikind)%gto_basis_set)
      END DO

      CALL timestop(handle)

   END SUBROUTINE spin_orbit_matrices_from_x2c

! **************************************************************************************************
!> \brief L^α_μν(R) = f_μν Σ_pq C_pμ L̃^α_pq(R) C_qν, α = x, y, z, in the atomic orbitals
!>        ϕ_μ = Σ_p C_pμ χ_p, with the screened-nuclear-spin-orbit factor
!>        f_μν = 1 - sqrt(Q(l_μ)/Z_μ) sqrt(Q(l_ν)/Z_ν) for the two-electron spin-orbit terms
!>        (Z_μ, l_μ: nuclear charge of the atom and angular momentum of ϕ_μ; Q(l): function
!>        screening_charge). C is block diagonal in the atoms, so every DBCSR block is contracted
!>        on its own.
!> \param qs_env ...
!> \param nimages number of cells R of the SCF; 1: Γ point only
!> \param cell_to_index index of cell R in the SCF matrices (only used with nimages > 1)
!> \param x2c_kpoints cells R of the primitive matrices (not associated: Γ point)
!> \param nimg number of cells R of the primitive matrices
!> \param contraction C_pμ of every kind, (primitive Gaussian p, atomic orbital μ, kind)
!> \param spin_orbit_rs L̃^α_pq(R) (α, cell R), blocks (A, B) of atoms A ≤ B
!> \param soc_matrix_rs L^α_μν(R) (α, cell R of the SCF), allocated here; k-points: antisymmetric
!>        DBCSR matrices, Γ point only: matrices without symmetry, both as
!>        V_SOC_xyz_from_pseudopotential
! **************************************************************************************************
   SUBROUTINE contract_with_screened_nuclear_factor(qs_env, nimages, cell_to_index, x2c_kpoints, &
                                                    nimg, contraction, spin_orbit_rs, &
                                                    soc_matrix_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: nimages
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(kpoint_type), POINTER                         :: x2c_kpoints
      INTEGER, INTENT(IN)                                :: nimg
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: contraction
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: spin_orbit_rs, soc_matrix_rs

      INTEGER                                            :: alpha, iatom, ikind, img, img_t, iset, &
                                                            ishell, jatom, jkind, mu, nkind, nsa, &
                                                            nsb, nu
      INTEGER, DIMENSION(3)                              :: cell
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: zeff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: sqrt_q_over_z
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block, block_t
      TYPE(all_potential_type), POINTER                  :: all_potential
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, soc_antisymmetric
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, nkind=nkind, particle_set=particle_set, qs_kind_set=qs_kind_set, &
                      matrix_s_kp=matrix_s, sab_orb=sab_orb)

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

      ! antisymmetric matrices with the blocks of the overlap matrix S_μν(R) of the SCF
      NULLIFY (soc_antisymmetric)
      CALL dbcsr_allocate_matrix_set(soc_antisymmetric, 3, nimages)
      DO alpha = 1, 3
         DO img = 1, nimages
            ALLOCATE (soc_antisymmetric(alpha, img)%matrix)
            CALL dbcsr_create(soc_antisymmetric(alpha, img)%matrix, &
                              template=matrix_s(1, 1)%matrix, &
                              matrix_type=dbcsr_type_antisymmetric)
            CALL cp_dbcsr_alloc_block_from_nbl(soc_antisymmetric(alpha, img)%matrix, sab_orb)
            CALL dbcsr_set(soc_antisymmetric(alpha, img)%matrix, 0.0_dp)
         END DO
      END DO

      ! every block (A, B) of cell R: C^T L̃^α C, then the factor f_μν of every element
      DO img = 1, nimg
         img_t = 1
         IF (nimages > 1) THEN
            cell(:) = x2c_kpoints%index_to_cell(:, img)
            img_t = cell_to_index(cell(1), cell(2), cell(3))
         END IF
         DO alpha = 1, 3
            CALL dbcsr_iterator_start(iter, spin_orbit_rs(alpha, img)%matrix)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, iatom, jatom, block)
               CALL dbcsr_get_block_p(matrix=soc_antisymmetric(alpha, img_t)%matrix, row=iatom, &
                                      col=jatom, block=block_t, found=found)
               CPASSERT(found)
               ikind = particle_set(iatom)%atomic_kind%kind_number
               jkind = particle_set(jatom)%atomic_kind%kind_number
               nsa = SIZE(block, 1)
               nsb = SIZE(block, 2)
               block_t(:, :) = MATMUL(TRANSPOSE(contraction(1:nsa, 1:SIZE(block_t, 1), ikind)), &
                                      MATMUL(block, contraction(1:nsb, 1:SIZE(block_t, 2), jkind)))
               DO nu = 1, SIZE(block_t, 2)
                  DO mu = 1, SIZE(block_t, 1)
                     block_t(mu, nu) = block_t(mu, nu)* &
                                       (1.0_dp - sqrt_q_over_z(mu, ikind)*sqrt_q_over_z(nu, jkind))
                  END DO
               END DO
            END DO
            CALL dbcsr_iterator_stop(iter)
         END DO
      END DO

      ! Γ point only: both triangles in matrices without symmetry, as
      ! V_SOC_xyz_from_pseudopotential
      IF (nimages == 1) THEN
         NULLIFY (soc_matrix_rs)
         CALL dbcsr_allocate_matrix_set(soc_matrix_rs, 3, 1)
         DO alpha = 1, 3
            ALLOCATE (soc_matrix_rs(alpha, 1)%matrix)
            CALL dbcsr_create(soc_matrix_rs(alpha, 1)%matrix, template=matrix_s(1, 1)%matrix, &
                              matrix_type=dbcsr_type_no_symmetry)
            CALL dbcsr_desymmetrize(soc_antisymmetric(alpha, 1)%matrix, &
                                    soc_matrix_rs(alpha, 1)%matrix)
         END DO
         CALL dbcsr_deallocate_matrix_set(soc_antisymmetric)
      ELSE
         soc_matrix_rs => soc_antisymmetric
      END IF

   END SUBROUTINE contract_with_screened_nuclear_factor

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

END MODULE x2c_spin_orbit_matrices
