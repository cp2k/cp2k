!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Hartree-Fock exchange of products of atomic orbitals with steep primitive Gaussians
!>        (all-electron basis sets), which the RI-RS grid cannot represent. Every atomic orbital is
!>        split into a diffuse and a steep part, ϕ_μ = v_μ + h_μ
!>        (split_ao_functions_into_diffuse_and_steep_parts). The products of the diffuse parts stay
!>        on the RI-RS grid, and
!>
!>          ϕ_μ ϕ_ν - v_μ v_ν = m_μ h_ν + h_μ m_ν,   m_μ = ½ (ϕ_μ + v_μ).
!>
!>        Each of the two terms is localised at the atom A of its steep part, and is fitted there
!>        with steep auxiliary functions S of the atom A, which are orthonormal with the interaction
!>        1/r,
!>
!>          m_μ h_λ ≈ Σ_(S∈A) D^S_μλ S,   D^S_μλ = (S|m_μ h_λ).
!>
!>        Near the atom A, all m_μ are combinations of a few functions a (numbers n_a), and all
!>        products are combinations of a few functions s = Σ_S Q_Ss S, whatever the size of the
!>        system,
!>
!>          D^S_μλ ≈ Σ_s Q_Ss Σ_a X^s_aλ T_aμ.
!>
!>        The functions a and h_λ of all atoms are numbered with e. RI-RS gives the exchange matrix
!>        K_νν' of the diffuse parts; the products with a steep part give K_νe (one steep product)
!>        and K_ee' (two steep products), see add_exchange_of_steep_products. All three are transformed
!>        to the atomic orbitals once: with i = {ν, e}, T_νμ = δ_νμ, T_λμ = δ_λμ and K_eν = 0,
!>
!>          K_μμ' = ½ Σ_ii' (T_iμ K_ii' T_i'μ' + T_iμ' K_ii' T_i'μ).
!> \par History
!>      12.2026 created
! **************************************************************************************************
MODULE ri_rs_steep_products
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom,&
                                              auto_ri_type
   USE aux_basis_set,                   ONLY: create_aux_basis
   USE basis_set_container_types,       ONLY: add_basis_set_to_container,&
                                              get_basis_from_container,&
                                              remove_basis_from_container
   USE basis_set_types,                 ONLY: combine_basis_sets,&
                                              copy_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type,&
                                              init_cphi_and_sphi,&
                                              init_orb_basis_set
   USE cell_types,                      ONLY: pbc
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_distribution_get, dbcsr_distribution_new, &
        dbcsr_distribution_release, dbcsr_distribution_type, dbcsr_finalize, dbcsr_get_block_p, &
        dbcsr_get_info, dbcsr_get_num_blocks, dbcsr_get_readonly_block_p, &
        dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, dbcsr_iterator_readonly_start, &
        dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_multiply, dbcsr_put_block, dbcsr_release, &
        dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry
   USE cp_dbcsr_operations,             ONLY: copy_fm_to_dbcsr
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale_and_add,&
                                              cp_fm_transpose
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_element,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_to_fm_submat_general,&
                                              cp_fm_type
   USE input_constants,                 ONLY: do_potential_coulomb
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE libint_wrapper,                  ONLY: libint_max_am
   USE mathconstants,                   ONLY: pi
   USE mathlib,                         ONLY: diamat_all
   USE orbital_pointers,                ONLY: init_orbital_pointers
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE ri_rs_ao_on_grid,                ONLY: lattice_images_in_range
   USE ri_rs_diffuse_steep_basis_sets,  ONLY: has_steep_primitives,&
                                              read_separating_exponents,&
                                              split_ao_functions_into_diffuse_and_steep_parts
   USE ri_rs_gamma_dbcsr_matrices,      ONLY: create_fm_from_dbcsr
   USE ri_rs_gamma_exchange,            ONLY: create_ao_matrix_in_phi_layout,&
                                              exchange_interaction_of_basis_functions
   USE ri_rs_three_centre_integrals,    ONLY: three_centre_context_create,&
                                              three_centre_context_release,&
                                              three_centre_integrals_of_atom_triple,&
                                              three_centre_workspace_create,&
                                              three_centre_workspace_release
   USE ri_rs_types,                     ONLY: ri_rs_env,&
                                              steep_products_of_atom_type,&
                                              steep_products_type,&
                                              three_centre_context_type,&
                                              three_centre_workspace_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_steep_products'

   PUBLIC :: add_exchange_of_steep_products, density_matrix_of_steep_products, &
             diffuse_parts_of_orbitals, fit_steep_products, interaction_of_steep_products, &
             split_ao_basis_and_create_auxiliary_functions
   ! for the forces (ri_rs_steep_products_forces)
   PUBLIC :: atoms_of_functions, basis_type_RI_and_S, blocks_at, blocks_of_this_rank, &
             create_grid_matrix_of_e, create_matrix_of_atoms, &
             images_near_steep_atom, interaction_of_ri_and_steep_functions, &
             interaction_with_fit_functions, potential_of_steep_functions, &
             potential_times_density_on_grid, products_with_density_matrix, &
             register_ri_and_steep_functions, remove_ri_and_steep_functions, writable_blocks_at

   ! Exponents of the S: from smallest_exponent_factor times the separating exponent of the diffuse
   ! and the steep primitives in steps of the factor exponent_ratio
   REAL(KIND=dp), PARAMETER, PRIVATE :: smallest_exponent_factor = 0.05_dp, exponent_ratio = 1.5_dp
   ! Eigenvalues of the Coulomb matrix of the Gaussians of one l, relative to the largest one: the
   ! eigenvectors below this value are not used for the S
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_coulomb_eigenvalue = 1.0E-9_dp
   ! The pivoted Cholesky decompositions that choose the functions a and s end when no vector has a
   ! rest above this norm √(ρ|ρ) (√Hartree); the error of a product m_μ h_λ is of this size. The
   ! forces leave out the derivative of this small rest
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_product_norm = 1.0E-6_dp
   ! name of the basis sets with the RI functions and the S of every element
   CHARACTER(LEN=*), PARAMETER :: basis_type_RI_and_S = "RI_HFX"
   ! largest l with a separating exponent of its own (SEPARATE_CORE_VALENCE_BASIS)
   INTEGER, PARAMETER, PRIVATE       :: l_max_separating_exponent = 19
   ! columns of a matrix product that one thread takes at a time
   INTEGER, PARAMETER, PRIVATE       :: columns_per_chunk = 64

CONTAINS

! **************************************************************************************************
!> \brief All-electron basis sets: diffuse and steep parts of the atomic orbitals and the steep
!>        auxiliary functions. Without steep primitives nothing is allocated.
!> \param qs_env ...
!> \param ri_rs_section input section with SEPARATE_CORE_VALENCE_BASIS
!> \param ao_basis_type basis set of the atomic orbitals in KIND: ORB, or AUX_FIT with ADMM
!> \param eps_filter accuracy of the radii of the basis functions
!> \param unit_nr output unit (> 0 on the writing rank)
!> \param steep basis sets, valence_aos and steep_aos on exit
! **************************************************************************************************
   SUBROUTINE split_ao_basis_and_create_auxiliary_functions(qs_env, ri_rs_section, ao_basis_type, &
                                                            eps_filter, unit_nr, steep)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      CHARACTER(LEN=*), INTENT(IN)                       :: ao_basis_type
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(steep_products_type), INTENT(INOUT)           :: steep

      INTEGER                                            :: ikind
      LOGICAL                                            :: split_basis
      REAL(KIND=dp) :: separating_exponent(0:l_max_separating_exponent)
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      ! every AO function stays on the RI-RS grid unless the input gives the exponent
      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, particle_set=particle_set)
      CALL section_vals_val_get(ri_rs_section, "SEPARATE_CORE_VALENCE_BASIS", explicit=split_basis)
      IF (.NOT. split_basis) RETURN
      CALL read_separating_exponents(ri_rs_section, separating_exponent)
      ALLOCATE (basis_set_AO(SIZE(qs_kind_set)))
      CALL basis_set_list_setup(basis_set_AO, ao_basis_type, qs_kind_set)
      IF (.NOT. has_steep_primitives(basis_set_AO, separating_exponent)) THEN
         DEALLOCATE (basis_set_AO)
         RETURN
      END IF

      CALL split_ao_functions_into_diffuse_and_steep_parts( &
         basis_set_AO, particle_set, separating_exponent, unit_nr, &
         steep%basis_set_AO_valence, steep%basis_set_AO_steep, steep%valence_aos, steep%steep_aos)
      ALLOCATE (steep%basis_set_S(SIZE(basis_set_AO)), steep%basis_set_AO_mean(SIZE(basis_set_AO)))
      DO ikind = 1, SIZE(basis_set_AO)
         CALL init_interaction_radii_orb_basis(steep%basis_set_AO_valence(ikind)%gto_basis_set, &
                                               eps_filter)
         CALL create_mean_of_full_and_diffuse_parts(basis_set_AO(ikind)%gto_basis_set, &
                                                    steep%basis_set_AO_steep(ikind)%gto_basis_set, &
                                                    steep%basis_set_AO_mean(ikind)%gto_basis_set)
         CALL init_interaction_radii_orb_basis(steep%basis_set_AO_mean(ikind)%gto_basis_set, &
                                               eps_filter)
         NULLIFY (steep%basis_set_S(ikind)%gto_basis_set)
         IF (.NOT. ASSOCIATED(steep%basis_set_AO_steep(ikind)%gto_basis_set)) CYCLE
         CALL init_interaction_radii_orb_basis(steep%basis_set_AO_steep(ikind)%gto_basis_set, &
                                               eps_filter)
         CALL create_steep_auxiliary_functions(basis_set_AO(ikind)%gto_basis_set, &
                                               steep%basis_set_AO_steep(ikind)%gto_basis_set, &
                                               separating_exponent, &
                                               steep%basis_set_S(ikind)%gto_basis_set)
         CALL init_interaction_radii_orb_basis(steep%basis_set_S(ikind)%gto_basis_set, eps_filter)
         IF (unit_nr > 0) THEN
            WRITE (unit_nr, '(T2,A,T71,I10)') 'Steep auxiliary functions of '// &
               TRIM(basis_set_AO(ikind)%gto_basis_set%name), &
               steep%basis_set_S(ikind)%gto_basis_set%nsgf
         END IF
      END DO
      DEALLOCATE (basis_set_AO)

   END SUBROUTINE split_ao_basis_and_create_auxiliary_functions

! **************************************************************************************************
!> \brief Basis set of the m_μ = ½ (ϕ_μ + v_μ) = ϕ_μ - ½ h_μ of one element
!> \param basis_AO atomic orbitals ϕ_μ
!> \param basis_steep steep parts h_μ with all primitives of their sets, not associated without
!>        steep primitives
!> \param basis_mean the m_μ
! **************************************************************************************************
   SUBROUTINE create_mean_of_full_and_diffuse_parts(basis_AO, basis_steep, basis_mean)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis_AO
      TYPE(gto_basis_set_type), POINTER                  :: basis_steep, basis_mean

      INTEGER                                            :: iset, iset_steep, n_pgf

      NULLIFY (basis_mean)
      CALL copy_gto_basis_set(basis_AO, basis_mean)
      IF (.NOT. ASSOCIATED(basis_steep)) RETURN
      ! the sets of basis_steep are sets of basis_AO in the same order
      iset_steep = 1
      DO iset = 1, basis_AO%nset
         IF (iset_steep > basis_steep%nset) EXIT
         n_pgf = basis_AO%npgf(iset)
         IF (basis_steep%npgf(iset_steep) /= n_pgf .OR. &
             basis_steep%lmin(iset_steep) /= basis_AO%lmin(iset) .OR. &
             basis_steep%lmax(iset_steep) /= basis_AO%lmax(iset)) CYCLE
         IF (ANY(basis_steep%zet(1:n_pgf, iset_steep) /= basis_AO%zet(1:n_pgf, iset))) CYCLE
         basis_mean%gcc(:, :, iset) = basis_mean%gcc(:, :, iset) - 0.5_dp*basis_steep%gcc(:, :, &
                                                                                          iset_steep)
         iset_steep = iset_steep + 1
      END DO
      CPASSERT(iset_steep == basis_steep%nset + 1)
      CALL init_cphi_and_sphi(basis_mean, lccon=.TRUE.)

   END SUBROUTINE create_mean_of_full_and_diffuse_parts

! **************************************************************************************************
!> \brief Steep auxiliary functions S of one element with l up to l_h + l_ϕ (l_h: largest l of a
!>        steep primitive, l_ϕ: largest l of an atomic orbital). The normalised Gaussians g_i of
!>        one l have exponents from smallest_exponent_factor times the separating exponent in
!>        steps of exponent_ratio up to the largest exponent of a product of two atomic orbitals,
!>        one of them with a steep part, that has this l or a higher one.
!>        With the eigenvalues j_n and the eigenvectors C_in of their Coulomb matrix J_ii' =
!>        (g_i|g_i'),
!>
!>          S_n = Σ_i g_i C_in/√j_n,   (S_n|S_n') = δ_nn',
!>
!>          J_ii' = 2π/(2l + 1) 2^(l + 3/2) (ab)^((2l - 1)/4) (a + b)^(-l - 1/2)
!>
!>        for the exponents a, b of g_i, g_i' (integral over the wave vectors of the product of the
!>        two Fourier transforms).
!> \param basis_AO atomic orbitals of the element
!> \param basis_steep their steep parts
!> \param separating_exponent largest exponent (bohr⁻²) of a diffuse primitive for each l
!> \param basis_S the functions S, one set for each l
! **************************************************************************************************
   SUBROUTINE create_steep_auxiliary_functions(basis_AO, basis_steep, separating_exponent, basis_S)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis_AO, basis_steep
      REAL(KIND=dp), INTENT(IN)                          :: separating_exponent(0:)
      TYPE(gto_basis_set_type), POINTER                  :: basis_S

      CHARACTER(LEN=default_string_length)               :: name
      INTEGER                                            :: i, iset, l, l_AO_max, l_h, l_S_max, &
                                                            l_steep, max_exponents, n
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: l_of_set, npgf
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: number_of_functions
      REAL(KIND=dp)                                      :: smallest_exponent
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: largest_exponent, largest_exponent_AO
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eigenvalues, exponents, overlap
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: coefficients

      ! 1. largest exponent of the atomic orbitals of every l and largest l of a steep part
      l_AO_max = MAXVAL(basis_AO%lmax)
      ALLOCATE (largest_exponent_AO(0:l_AO_max))
      largest_exponent_AO(:) = 0.0_dp
      DO iset = 1, basis_AO%nset
         DO l = basis_AO%lmin(iset), basis_AO%lmax(iset)
            largest_exponent_AO(l) = MAX(largest_exponent_AO(l), &
                                         MAXVAL(basis_AO%zet(1:basis_AO%npgf(iset), iset)))
         END DO
      END DO
      l_steep = MAXVAL(basis_steep%lmax)
      l_S_max = l_steep + l_AO_max
      IF (l_S_max > libint_max_am) THEN
         CALL cp_abort(__LOCATION__, &
                       "The steep functions of the basis set "//TRIM(basis_AO%name)// &
                       " need auxiliary functions with a larger l than libint of this build has.")
      END IF

      ! 2. exponents of every l: a product of a steep part (l_h) and an atomic orbital (l) has
      ! angular momenta up to l_h + l; the largest exponent is not smaller than the one of a higher l
      ALLOCATE (largest_exponent(0:l_S_max))
      largest_exponent(:) = 0.0_dp
      DO l_h = 0, l_steep
         DO l = 0, l_AO_max
            largest_exponent(l_h + l) = MAX(largest_exponent(l_h + l), &
                                            largest_exponent_AO(l_h) + largest_exponent_AO(l))
         END DO
      END DO
      DO l = l_S_max - 1, 0, -1
         largest_exponent(l) = MAX(largest_exponent(l), largest_exponent(l + 1))
      END DO
      smallest_exponent = smallest_exponent_factor*MINVAL(separating_exponent(0:l_steep))
      ALLOCATE (l_of_set(l_S_max + 1), npgf(l_S_max + 1))
      l_of_set(:) = [(l, l=0, l_S_max)]
      npgf(:) = CEILING(LOG(largest_exponent/smallest_exponent)/LOG(exponent_ratio)) + 1
      max_exponents = MAXVAL(npgf)
      ALLOCATE (exponents(max_exponents, l_S_max + 1))
      exponents(:, :) = SPREAD([(smallest_exponent*exponent_ratio**(i - 1), i=1, max_exponents)], &
                               2, l_S_max + 1)

      ! 3. eigenvectors of the Coulomb matrix of every l; diamat_all sorts the eigenvalues j_n
      ! upwards
      ALLOCATE (coefficients(max_exponents, max_exponents, l_S_max + 1), &
                eigenvalues(max_exponents, l_S_max + 1), &
                number_of_functions(0:l_S_max, l_S_max + 1))
      number_of_functions(:, :) = 0
      DO iset = 1, l_S_max + 1
         l = l_of_set(iset)
         n = npgf(iset)
         ASSOCIATE (a => exponents(1:n, iset))
            DO i = 1, n
               coefficients(1:n, i, iset) = 2.0_dp*pi/REAL(2*l + 1, KIND=dp)*2.0_dp**(l + 1.5_dp)* &
                                            (a*a(i))**(0.25_dp*(2*l - 1))/(a + a(i))**(l + 0.5_dp)
            END DO
         END ASSOCIATE
         CALL diamat_all(coefficients(1:n, 1:n, iset), eigenvalues(1:n, iset))
         number_of_functions(l, iset) = COUNT(eigenvalues(1:n, iset) > &
                                              eps_coulomb_eigenvalue*eigenvalues(n, iset))
      END DO

      ! 4. basis set of the S_n; init_orb_basis_set normalises Σ_i g_i C_in to the overlap 1
      name = "STEEP-"//TRIM(basis_AO%name)
      CALL init_orbital_pointers(l_S_max)
      NULLIFY (basis_S)
      CALL create_aux_basis(basis_S, name, l_S_max + 1, l_of_set, l_of_set, number_of_functions, &
                            npgf, exponents)
      basis_S%norm_type = 2
      DO iset = 1, l_S_max + 1
         n = npgf(iset)
         basis_S%gcc(1:n, 1:basis_S%nshell(iset), iset) = &
            coefficients(1:n, n - basis_S%nshell(iset) + 1:n, iset)
      END DO
      CALL init_orb_basis_set(basis_S)
      DO iset = 1, l_S_max + 1
         n = npgf(iset)
         l = l_of_set(iset)
         ALLOCATE (overlap(n, n))
         ASSOCIATE (a => exponents(1:n, iset))
            DO i = 1, n
               overlap(:, i) = (2.0_dp*SQRT(a*a(i))/(a + a(i)))**(l + 1.5_dp)
            END DO
         END ASSOCIATE
         DO i = n - basis_S%nshell(iset) + 1, n
            ASSOCIATE (C => coefficients(1:n, i, iset), i_shell => i - n + basis_S%nshell(iset))
               basis_S%gcc(1:n, i_shell, iset) = basis_S%gcc(1:n, i_shell, iset)* &
                                                 SQRT(DOT_PRODUCT(C, MATMUL(overlap, C))/ &
                                                      eigenvalues(i, iset))
            END ASSOCIATE
         END DO
         DEALLOCATE (overlap)
      END DO
      CALL init_cphi_and_sphi(basis_S, lccon=.TRUE.)

   END SUBROUTINE create_steep_auxiliary_functions

! **************************************************************************************************
!> \brief Coefficients D^S_μλ = (S|m_μ h_λ) ≈ Σ_s Q_Ss Σ_a X^s_aλ T_aμ of every atom with steep
!>        functions, summed over all images of the atom of μ
!> \param ri_rs atoms, cell, ranks and ϕ_μ(r_l)
!> \param blacs_env process grid of T
!> \param steep basis sets on entry, atoms and T on exit
! **************************************************************************************************
   SUBROUTINE fit_steep_products(ri_rs, blacs_env, steep)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(steep_products_type), INTENT(INOUT)           :: steep

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fit_steep_products'

      INTEGER                                            :: handle, i, iatom, j, my_pcol, my_prow, &
                                                            n_ao, n_e, n_S, n_steep, n_valence, &
                                                            npcols, nprows, owner
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_ao, atoms, n_a, n_fit
      LOGICAL                                            :: is_needed
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: T
      TYPE(coulomb_operator_type)                        :: coulomb
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: T_of_atom
      TYPE(dbcsr_distribution_type)                      :: distribution
      TYPE(three_centre_context_type)                    :: context

      CALL timeset(routineN, handle)

      CALL atoms_of_functions(ri_rs, steep%basis_set_AO_mean, atom_of_ao)
      n_ao = SIZE(atom_of_ao)
      ALLOCATE (atoms, SOURCE=PACK([(iatom, iatom=1, ri_rs%n_atom)], &
                                   [(ANY(atom_of_ao(steep%steep_aos) == iatom), iatom=1, ri_rs%n_atom)]))

      ! 1. X^s_aλ, Q_Ss and T_aμ of the atoms of this rank
      coulomb%potential_type = do_potential_coulomb
      CALL three_centre_context_create(context, coulomb, steep%basis_set_AO_mean, &
                                       steep%basis_set_AO_steep, steep%basis_set_S, &
                                       ri_rs%atomic_kind_set, ri_rs%cell, ri_rs%n_atom, &
                                       ri_rs%para_env, ri_rs%particle_set)
      ALLOCATE (steep%atoms(SIZE(atoms)), T_of_atom(SIZE(atoms)), n_a(SIZE(atoms)), &
                n_fit(SIZE(atoms)))
      n_a(:) = 0
      n_fit(:) = 0
      DO i = 1, SIZE(atoms)
         steep%atoms(i)%atom = atoms(i)
         ALLOCATE (steep%atoms(i)%steep_aos, SOURCE=PACK(steep%steep_aos, &
                                                         atom_of_ao(steep%steep_aos) == atoms(i)))
         IF (MODULO(i, ri_rs%para_env%num_pe) /= ri_rs%para_env%mepos) CYCLE
         CALL fit_steep_products_of_atom(ri_rs, context, atom_of_ao, steep%atoms(i), &
                                         T_of_atom(i)%array)
         n_a(i) = steep%atoms(i)%n_a
         n_fit(i) = steep%atoms(i)%n_fit
      END DO
      CALL three_centre_context_release(context)
      CALL ri_rs%para_env%sum(n_a)
      CALL ri_rs%para_env%sum(n_fit)
      steep%atoms(:)%n_a = n_a
      steep%atoms(:)%n_fit = n_fit

      ! 2. T with the rows of the diffuse parts, Q (small) on all ranks, and X on the ranks in the
      !    process row or column of the atom
      n_valence = SIZE(steep%valence_aos)
      n_e = SUM(n_a) + SIZE(steep%steep_aos)
      CALL create_selection_of_rows(steep%valence_aos, n_valence + n_e, n_ao, blacs_env, steep%T)
      CALL dbcsr_get_info(ri_rs%mat_phi_mu_l, distribution=distribution)
      CALL dbcsr_distribution_get(distribution, nprows=nprows, npcols=npcols, myprow=my_prow, &
                                  mypcol=my_pcol)
      n_e = n_valence
      DO i = 1, SIZE(atoms)
         ASSOCIATE (products => steep%atoms(i))
            owner = MODULO(i, ri_rs%para_env%num_pe)
            n_steep = SIZE(products%steep_aos)
            n_S = steep%basis_set_S(ri_rs%particle_set(products%atom)%atomic_kind%kind_number)% &
                  gto_basis_set%nsgf
            ALLOCATE (T(products%n_a, n_ao))
            IF (owner == ri_rs%para_env%mepos) THEN
               T(:, :) = T_of_atom(i)%array
               DEALLOCATE (T_of_atom(i)%array)
            ELSE
               ALLOCATE (products%X(products%n_fit, products%n_a, n_steep), &
                         products%Q(n_S, products%n_fit))
            END IF
            CALL ri_rs%para_env%bcast(T, owner)
            CALL ri_rs%para_env%bcast(products%X, owner)
            CALL ri_rs%para_env%bcast(products%Q, owner)
            CALL cp_fm_set_submatrix(steep%T, T, start_row=n_e + 1)
            DO j = 1, n_steep
               CALL cp_fm_set_element(steep%T, n_e + products%n_a + j, products%steep_aos(j), &
                                      1.0_dp)
            END DO
            n_e = n_e + products%n_a + n_steep
            DEALLOCATE (T)
            is_needed = MOD(products%atom - 1, nprows) == my_prow .OR. &
                        MOD(products%atom - 1, npcols) == my_pcol
            IF (.NOT. is_needed) DEALLOCATE (products%X)
         END ASSOCIATE
      END DO

      IF (ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs%unit_nr, '(T2,A,T71,I10)') &
            'RI-RS HFX: functions for the products with a steep part', n_e - n_valence, &
            'RI-RS HFX: fit functions of these products', SUM(n_fit)
      END IF

      CALL timestop(handle)

   END SUBROUTINE fit_steep_products

! **************************************************************************************************
!> \brief Atom of every function of a basis set, in the order of the atoms
!> \param ri_rs atoms
!> \param basis_set basis set of every element
!> \param atom_of_function ...
! **************************************************************************************************
   SUBROUTINE atoms_of_functions(ri_rs, basis_set, atom_of_function)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: atom_of_function

      INTEGER                                            :: i, iatom
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_functions

      ALLOCATE (n_functions, &
                SOURCE=[(basis_set(ri_rs%particle_set(iatom)%atomic_kind%kind_number)% &
                         gto_basis_set%nsgf, iatom=1, ri_rs%n_atom)])
      ALLOCATE (atom_of_function, &
                SOURCE=[((iatom, i=1, n_functions(iatom)), iatom=1, ri_rs%n_atom)])

   END SUBROUTINE atoms_of_functions

! **************************************************************************************************
!> \brief X^s_aλ, Q_Ss and T_aμ of one atom,
!>
!>          D^S_μλ = (S|m_μ h_λ) ≈ Σ_a D^S_aλ T_aμ,   D^S_aλ = Σ_μ D^S_μλ T_aμ ≈ Σ_s Q_Ss X^s_aλ
!>
!>        with the orthonormal vectors T_a of the space of all D^S_·λ and Q_s of the space of all
!>        D^·_aλ
!> \param ri_rs atoms, cell and ranks
!> \param context basis sets m, h and S of the integrals with the Coulomb interaction
!> \param atom_of_ao atom of every atomic orbital, in the order of the atoms
!> \param products atom and its λ on entry; X, Q and their sizes on exit
!> \param T T_aμ for all μ, allocated here
! **************************************************************************************************
   SUBROUTINE fit_steep_products_of_atom(ri_rs, context, atom_of_ao, products, T)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(three_centre_context_type), INTENT(IN)        :: context
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_ao
      TYPE(steep_products_of_atom_type), INTENT(INOUT)   :: products
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: T

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fit_steep_products_of_atom'

      INTEGER                                            :: first, handle, lambda, n, n_near, n_S, &
                                                            n_steep
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: near_aos
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: products_of_D, V
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: D, D_a

      CALL timeset(routineN, handle)

      ! 1. D^S_μλ for the μ of the atoms near the atom
      CALL integrals_of_steep_products(ri_rs, context, products%atom, atom_of_ao, near_aos, D)
      n_S = SIZE(D, 1)
      n_near = SIZE(D, 2)
      n_steep = SIZE(D, 3)

      ! 2. T_aμ from Σ_Sλ D^S_μλ D^S_νλ
      ALLOCATE (products_of_D(n_near, n_near))
      products_of_D(:, :) = 0.0_dp
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) PRIVATE(first, lambda, n) &
!$OMP    SHARED(D, n_near, n_S, n_steep, products_of_D)
      DO first = 1, n_near, columns_per_chunk
         n = MIN(columns_per_chunk, n_near - first + 1)
         DO lambda = 1, n_steep
            CALL dgemm("T", "N", n_near, n, n_S, 1.0_dp, D(1, 1, lambda), n_S, &
                       D(1, first, lambda), n_S, 1.0_dp, products_of_D(1, first), n_near)
         END DO
      END DO
!$OMP END PARALLEL DO
      CALL orthonormal_vectors_of_range(products_of_D, eps_product_norm, V)
      products%n_a = SIZE(V, 2)
      ALLOCATE (T(products%n_a, SIZE(atom_of_ao)))
      T(:, :) = 0.0_dp
      T(:, near_aos) = TRANSPOSE(V)

      ! 3. D^S_aλ, Q_Ss from Σ_aλ D^S_aλ D^S'_aλ, and X^s_aλ
      ALLOCATE (D_a(n_S, products%n_a, n_steep))
!$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(lambda) SHARED(D, D_a, n_near, n_S, n_steep, products, V)
      DO lambda = 1, n_steep
         CALL dgemm("N", "N", n_S, products%n_a, n_near, 1.0_dp, D(1, 1, lambda), n_S, V, n_near, &
                    0.0_dp, D_a(1, 1, lambda), n_S)
      END DO
!$OMP END PARALLEL DO
      DEALLOCATE (D, products_of_D)
      ALLOCATE (products_of_D(n_S, n_S))
      CALL dgemm("N", "T", n_S, n_S, products%n_a*n_steep, 1.0_dp, D_a, n_S, D_a, n_S, 0.0_dp, &
                 products_of_D, n_S)
      CALL orthonormal_vectors_of_range(products_of_D, eps_product_norm, products%Q)
      products%n_fit = SIZE(products%Q, 2)
      ALLOCATE (products%X(products%n_fit, products%n_a, n_steep))
      CALL dgemm("T", "N", products%n_fit, products%n_a*n_steep, n_S, 1.0_dp, products%Q, n_S, &
                 D_a, n_S, 0.0_dp, products%X, products%n_fit)

      CALL timestop(handle)

   END SUBROUTINE fit_steep_products_of_atom

! **************************************************************************************************
!> \brief Orthonormal vectors V_k with g_i ≈ Σ_k V_ik Σ_j V_jk g_j for vectors g_i that are given by
!>        their scalar products G_ij = g_i·g_j: Cholesky decomposition of G with the largest
!>        remaining norm as the next pivot, then orthonormalisation. At least one vector, so that no
!>        matrix is empty
!> \param G G_ij
!> \param eps the Cholesky decomposition ends when no g_i has a part with a norm above ε outside the
!>        space of the pivot vectors
!> \param V V_ik
! **************************************************************************************************
   SUBROUTINE orthonormal_vectors_of_range(G, eps, V)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: G
      REAL(KIND=dp), INTENT(IN)                          :: eps
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: V

      INTEGER                                            :: i, info, k, n, pivot
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: norm2_of_rest, tau, work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: L

      n = SIZE(G, 1)
      ALLOCATE (L(n, n), norm2_of_rest(n))
      norm2_of_rest(:) = [(G(i, i), i=1, n)]
      k = 0
      DO WHILE (k < n)
         pivot = MAXLOC(norm2_of_rest, DIM=1)
         IF (norm2_of_rest(pivot) <= eps**2 .AND. k > 0) EXIT
         L(:, k + 1) = G(:, pivot)
         CALL dgemv("N", n, k, -1.0_dp, L, n, L(pivot, 1), n, 1.0_dp, L(1, k + 1), 1)
         L(:, k + 1) = L(:, k + 1)/SQRT(MAX(norm2_of_rest(pivot), TINY(1.0_dp)))
         norm2_of_rest(:) = norm2_of_rest - L(:, k + 1)**2
         ! the rest of the pivot is zero up to rounding errors
         norm2_of_rest(pivot) = 0.0_dp
         k = k + 1
      END DO

      ALLOCATE (V(n, k), tau(k), work(MAX(1, k*columns_per_chunk)))
      V(:, :) = L(:, 1:k)
      CALL dgeqrf(n, k, V, n, tau, work, SIZE(work), info)
      CPASSERT(info == 0)
      CALL dorgqr(n, k, k, V, n, tau, work, SIZE(work), info)
      CPASSERT(info == 0)

   END SUBROUTINE orthonormal_vectors_of_range

! **************************************************************************************************
!> \brief (S|m_μ(r - T) h_λ) summed over T for the S and the steep functions h_λ of one atom
!> \param ri_rs atoms and cell
!> \param context basis sets m, h and S of the integrals with the Coulomb interaction
!> \param atom_A the atom
!> \param atom_of_ao atom of every atomic orbital, in the order of the atoms
!> \param near_aos the μ of all atoms with an image near the atom
!> \param integrals the integrals as (S, number of μ in near_aos, λ)
! **************************************************************************************************
   SUBROUTINE integrals_of_steep_products(ri_rs, context, atom_A, atom_of_ao, near_aos, integrals)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(three_centre_context_type), INTENT(IN)        :: context
      INTEGER, INTENT(IN)                                :: atom_A
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_ao
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: near_aos
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: integrals

      CHARACTER(LEN=*), PARAMETER :: routineN = 'integrals_of_steep_products'

      INTEGER                                            :: handle, i, image, j, lambda, n_images, &
                                                            n_S, n_steep
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_image, shift
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cell_of_image
      LOGICAL                                            :: screened
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: m_h_S
      TYPE(three_centre_workspace_type)                  :: workspace

      CALL timeset(routineN, handle)

      CALL images_near_steep_atom(ri_rs, context, atom_A, atom_of_ao, atom_of_image, &
                                  cell_of_image, near_aos, shift)
      n_images = SIZE(atom_of_image)
      n_steep = context%basis_k(context%kind_of(atom_A))%gto_basis_set%nsgf
      n_S = context%basis_i(context%kind_of(atom_A))%gto_basis_set%nsgf
      ALLOCATE (integrals(n_S, SIZE(near_aos), n_steep))
      integrals(:, :, :) = 0.0_dp

!$OMP PARALLEL DEFAULT(NONE) PRIVATE(i, image, j, lambda, m_h_S, screened, workspace) &
!$OMP    SHARED(atom_A, atom_of_image, cell_of_image, context, integrals, n_images, n_S, &
!$OMP           n_steep, shift)
      CALL three_centre_workspace_create(workspace, context)
!$OMP DO SCHEDULE(DYNAMIC)
      DO image = 1, n_images
         j = atom_of_image(image)
         ALLOCATE (m_h_S(context%basis_j(context%kind_of(j))%gto_basis_set%nsgf, n_steep, n_S))
         m_h_S(:, :, :) = 0.0_dp
         CALL three_centre_integrals_of_atom_triple(m_h_S, context, workspace, j, atom_A, atom_A, &
                                                    cell_j=cell_of_image(:, image), &
                                                    screened=screened)
         IF (.NOT. screened) THEN
!$OMP CRITICAL (add_integrals_of_image)
            DO lambda = 1, n_steep
               DO i = 1, SIZE(m_h_S, 1)
                  integrals(:, shift(j) + i, lambda) = integrals(:, shift(j) + i, lambda) + &
                                                       m_h_S(i, lambda, :)
               END DO
            END DO
!$OMP END CRITICAL (add_integrals_of_image)
         END IF
         DEALLOCATE (m_h_S)
      END DO
!$OMP END DO
      CALL three_centre_workspace_release(workspace)
!$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE integrals_of_steep_products

! **************************************************************************************************
!> \brief Images of all atoms whose functions m_μ overlap with the steep functions h_λ of one atom
!> \param ri_rs atoms and cell
!> \param context basis sets m and h
!> \param atom_A the atom of the h_λ
!> \param atom_of_ao atom of every atomic orbital, in the order of the atoms
!> \param atom_of_image atom of every image
!> \param cell_of_image cell T of every image, (direction, image)
!> \param near_aos the μ of all atoms with an image
!> \param shift the functions of atom j are the numbers shift(j) + 1, ... in near_aos
! **************************************************************************************************
   SUBROUTINE images_near_steep_atom(ri_rs, context, atom_A, atom_of_ao, atom_of_image, &
                                     cell_of_image, near_aos, shift)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(three_centre_context_type), INTENT(IN)        :: context
      INTEGER, INTENT(IN)                                :: atom_A
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_ao
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: atom_of_image
      INTEGER, ALLOCATABLE, DIMENSION(:, :), INTENT(OUT) :: cell_of_image
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: near_aos, shift

      INTEGER                                            :: i, i_pass, j, n, T1, T2, T3
      INTEGER, DIMENSION(3)                              :: T_first, T_last
      REAL(KIND=dp)                                      :: radius
      REAL(KIND=dp), DIMENSION(3)                        :: r_Aj, r_AjT

      ! the first pass counts the images
      DO i_pass = 1, 2
         n = 0
         DO j = 1, ri_rs%n_atom
            radius = context%basis_j(context%kind_of(j))%gto_basis_set%kind_radius + &
                     context%basis_k(context%kind_of(atom_A))%gto_basis_set%kind_radius
            r_Aj(:) = pbc(ri_rs%particle_set(j)%r, ri_rs%cell) - &
                      pbc(ri_rs%particle_set(atom_A)%r, ri_rs%cell)
            CALL lattice_images_in_range(ri_rs%cell, r_Aj, radius, T_first, T_last)
            DO T1 = T_first(1), T_last(1)
               DO T2 = T_first(2), T_last(2)
                  DO T3 = T_first(3), T_last(3)
                     r_AjT(:) = r_Aj + MATMUL(ri_rs%cell%hmat, REAL([T1, T2, T3], KIND=dp))
                     IF (NORM2(r_AjT) > radius) CYCLE
                     n = n + 1
                     IF (i_pass == 1) CYCLE
                     atom_of_image(n) = j
                     cell_of_image(:, n) = [T1, T2, T3]
                  END DO
               END DO
            END DO
         END DO
         IF (i_pass == 1) ALLOCATE (atom_of_image(n), cell_of_image(3, n))
      END DO
      ALLOCATE (near_aos, SOURCE=PACK([(i, i=1, SIZE(atom_of_ao))], &
                                      [(ANY(atom_of_image == atom_of_ao(i)), i=1, SIZE(atom_of_ao))]))
      ALLOCATE (shift, SOURCE=[(COUNT(atom_of_ao(near_aos) < j), j=1, ri_rs%n_atom)])

   END SUBROUTINE images_near_steep_atom

! **************************************************************************************************
!> \brief W_ss' = (s|v|s') and the potential U_ls = Σ_P Z_lP Σ_P' M⁺_PP' (P'|v|s) at the grid points
!>        for the interaction v of the exchange
!> \param qs_env ...
!> \param ri_rs grid matrices ϕ_μ(r_l) (diffuse parts) and Z_lP
!> \param basis_set_RI RI functions of every element
!> \param auto_ri AUTO_RI contraction of the RI functions
!> \param matrix_M_inverse M⁺ in the column layout of Z_lP
!> \param blacs_env process grid
!> \param potential v
!> \param steep interaction and potential_on_grid on exit
! **************************************************************************************************
   SUBROUTINE interaction_of_steep_products(qs_env, ri_rs, basis_set_RI, auto_ri, &
                                            matrix_M_inverse, blacs_env, potential, steep)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set_RI
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_M_inverse
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      TYPE(steep_products_type), INTENT(INOUT)           :: steep

      CHARACTER(LEN=*), PARAMETER :: routineN = 'interaction_of_steep_products'

      INTEGER                                            :: handle, i
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_RI_of_kind
      TYPE(dbcsr_type)                                   :: matrix_V, V_Ps

      CALL timeset(routineN, handle)

      ! 1. v between all RI functions P (AUTO_RI: reference functions) and S
      CALL interaction_of_ri_and_steep_functions(qs_env, ri_rs, basis_set_RI, steep%basis_set_S, &
                                                 blacs_env, potential, n_RI_of_kind, matrix_V)

      ! 2. V_Ps = Σ_S (P|v|S) Q_Ss and W_ss' = Σ_SS' Q_Ss (S|v|S') Q_S's'
      CALL interaction_with_fit_functions(ri_rs, auto_ri, steep, matrix_M_inverse, matrix_V, &
                                          n_RI_of_kind, [(i, i=1, SIZE(steep%atoms))], V_Ps, &
                                          W_ss=steep%interaction)
      CALL dbcsr_release(matrix_V)

      ! 3. U_ls = Σ_P Z_lP Σ_P' M⁺_PP' V_P's
      CALL potential_of_steep_functions(ri_rs, matrix_M_inverse, V_Ps, steep%potential_on_grid)
      CALL dbcsr_release(V_Ps)

      CALL timestop(handle)

   END SUBROUTINE interaction_of_steep_products

! **************************************************************************************************
!> \brief V_IJ = (I|v|J) between the functions {P, S} of all atoms, one block for each pair of atoms
!> \param qs_env ...
!> \param ri_rs atoms and ϕ_μ(r_l)
!> \param basis_set_RI functions P of every element
!> \param basis_set_S functions S of every element
!> \param blacs_env process grid
!> \param potential v
!> \param n_RI_of_kind number of the P of every element
!> \param matrix_V V_IJ, created here
! **************************************************************************************************
   SUBROUTINE interaction_of_ri_and_steep_functions(qs_env, ri_rs, basis_set_RI, basis_set_S, &
                                                    blacs_env, potential, n_RI_of_kind, matrix_V)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set_RI, basis_set_S
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: n_RI_of_kind
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix_V

      INTEGER                                            :: iatom
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atoms, n_functions, n_S_of_kind
      REAL(KIND=dp)                                      :: madelung_scale
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_V

      CALL register_ri_and_steep_functions(qs_env, basis_set_RI, basis_set_S, ri_rs%eps_filter, &
                                           n_RI_of_kind, n_S_of_kind)
      ALLOCATE (atoms(ri_rs%n_atom), n_functions(ri_rs%n_atom))
      DO iatom = 1, ri_rs%n_atom
         ASSOCIATE (ikind => ri_rs%particle_set(iatom)%atomic_kind%kind_number)
            atoms(iatom) = iatom
            n_functions(iatom) = n_RI_of_kind(ikind) + n_S_of_kind(ikind)
         END ASSOCIATE
      END DO
      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=SUM(n_functions), &
                               ncol_global=SUM(n_functions))
      CALL exchange_interaction_of_basis_functions(qs_env, fm_struct, potential, &
                                                   basis_type_RI_and_S, -1, fm_V, madelung_scale)
      CALL remove_ri_and_steep_functions(qs_env)
      CALL cp_fm_struct_release(fm_struct)
      CALL create_matrix_of_atoms(ri_rs, atoms, n_functions, "V", matrix_V, row_atoms=atoms, &
                                  row_sizes=n_functions)
      CALL copy_fm_to_dbcsr(fm_V(1, 1), matrix_V, keep_sparsity=.FALSE.)
      CALL cp_fm_release(fm_V)

   END SUBROUTINE interaction_of_ri_and_steep_functions

! **************************************************************************************************
!> \brief V_Ps = Σ_S (P|v|S) Q_Ss and W_ss' = Σ_SS' Q_Ss (S|v|S') Q_S's' for the s (s') of some
!>        atoms
!> \param ri_rs ϕ_μ(r_l)
!> \param auto_ri AUTO_RI contraction of the RI functions P
!> \param steep Q_Ss of the atoms with steep products
!> \param matrix_M_inverse matrix with the rows P
!> \param matrix_V interaction_of_ri_and_steep_functions
!> \param n_RI_of_kind number of RI functions in matrix_V of every element
!> \param columns numbers in steep%atoms of the atoms of the columns
!> \param V_Ps created here
!> \param W_ss created here if present
!> \param all_steep_functions the columns are all S instead of the s
! **************************************************************************************************
   SUBROUTINE interaction_with_fit_functions(ri_rs, auto_ri, steep, matrix_M_inverse, matrix_V, &
                                             n_RI_of_kind, columns, V_Ps, W_ss, all_steep_functions)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_M_inverse, matrix_V
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_RI_of_kind, columns
      TYPE(dbcsr_type), INTENT(OUT)                      :: V_Ps
      TYPE(dbcsr_type), INTENT(OUT), OPTIONAL            :: W_ss
      LOGICAL, INTENT(IN), OPTIONAL                      :: all_steep_functions

      INTEGER                                            :: i, iatom, j, jatom, n_RI
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: col_of_atom, col_sizes, row_of_atom
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: sizes_P
      LOGICAL                                            :: contract
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: U_Pp, V_s
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: V
      TYPE(dbcsr_iterator_type)                          :: iterator

      contract = .TRUE.
      IF (PRESENT(all_steep_functions)) contract = .NOT. all_steep_functions
      ALLOCATE (row_of_atom(ri_rs%n_atom), col_of_atom(ri_rs%n_atom))
      row_of_atom(:) = 0
      row_of_atom(steep%atoms(:)%atom) = [(i, i=1, SIZE(steep%atoms))]
      col_of_atom(:) = 0
      col_of_atom(steep%atoms(columns)%atom) = [(j, j=1, SIZE(columns))]
      ALLOCATE (col_sizes(SIZE(columns)))
      col_sizes(:) = [(SIZE(steep%atoms(columns(j))%Q, MERGE(2, 1, contract)), j=1, SIZE(columns))]
      CALL dbcsr_get_info(matrix_M_inverse, row_blk_size=sizes_P)
      CALL create_matrix_of_atoms(ri_rs, steep%atoms(columns)%atom, col_sizes, "V_Ps", V_Ps, &
                                  row_atoms=[(iatom, iatom=1, ri_rs%n_atom)], row_sizes=sizes_P)
      IF (PRESENT(W_ss)) THEN
         CALL create_matrix_of_atoms(ri_rs, steep%atoms(columns)%atom, col_sizes, "W_ss", W_ss, &
                                     row_atoms=steep%atoms(:)%atom, row_sizes=steep%atoms(:)%n_fit)
      END IF

      CALL dbcsr_iterator_readonly_start(iterator, matrix_V)
      DO WHILE (dbcsr_iterator_blocks_left(iterator))
         CALL dbcsr_iterator_next_block(iterator, iatom, jatom, V)
         j = col_of_atom(jatom)
         IF (j == 0) CYCLE
         n_RI = n_RI_of_kind(ri_rs%particle_set(jatom)%atomic_kind%kind_number)
         IF (contract) THEN
            ALLOCATE (V_s, SOURCE=MATMUL(V(:, n_RI + 1:), steep%atoms(columns(j))%Q))
         ELSE
            ALLOCATE (V_s, SOURCE=V(:, n_RI + 1:))
         END IF
         n_RI = n_RI_of_kind(ri_rs%particle_set(iatom)%atomic_kind%kind_number)
         IF (auto_ri%enabled) THEN
            CALL auto_ri_contraction_of_atom(auto_ri, iatom, U_Pp)
            CALL dbcsr_put_block(V_Ps, iatom, j, MATMUL(TRANSPOSE(U_Pp), V_s(:n_RI, :)))
         ELSE
            CALL dbcsr_put_block(V_Ps, iatom, j, V_s(:n_RI, :))
         END IF
         i = row_of_atom(iatom)
         IF (i > 0 .AND. PRESENT(W_ss)) THEN
            CALL dbcsr_put_block(W_ss, i, j, MATMUL(TRANSPOSE(steep%atoms(i)%Q), V_s(n_RI + 1:, :)))
         END IF
         DEALLOCATE (V_s)
      END DO
      CALL dbcsr_iterator_stop(iterator)
      CALL dbcsr_finalize(V_Ps)
      IF (PRESENT(W_ss)) CALL dbcsr_finalize(W_ss)

   END SUBROUTINE interaction_with_fit_functions

! **************************************************************************************************
!> \brief Potential U_ls = Σ_P Z_lP Σ_P' M⁺_PP' V_P's of steep functions s at the grid points
!> \param ri_rs Z_lP
!> \param matrix_M_inverse M⁺ in the column layout of Z_lP
!> \param V_Ps (P|v|s)
!> \param U_ls created here
! **************************************************************************************************
   SUBROUTINE potential_of_steep_functions(ri_rs, matrix_M_inverse, V_Ps, U_ls)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_M_inverse, V_Ps
      TYPE(dbcsr_type), INTENT(OUT)                      :: U_ls

      CHARACTER(LEN=*), PARAMETER :: routineN = 'potential_of_steep_functions'

      INTEGER                                            :: handle
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk, col_dist, grid_blk, grid_dist
      TYPE(dbcsr_distribution_type)                      :: col_distribution, distribution, &
                                                            grid_distribution
      TYPE(dbcsr_type)                                   :: M_inverse_V

      CALL timeset(routineN, handle)

      CALL dbcsr_create(M_inverse_V, template=V_Ps)
      CALL dbcsr_multiply("N", "N", 1.0_dp, matrix_M_inverse, V_Ps, 0.0_dp, M_inverse_V)
      CALL dbcsr_get_info(V_Ps, distribution=col_distribution, col_blk_size=col_blk)
      CALL dbcsr_distribution_get(col_distribution, col_dist=col_dist)
      CALL dbcsr_get_info(ri_rs%mat_phi_mu_l, distribution=grid_distribution, row_blk_size=grid_blk)
      CALL dbcsr_distribution_get(grid_distribution, row_dist=grid_dist)
      CALL dbcsr_distribution_new(distribution, template=grid_distribution, row_dist=grid_dist, &
                                  col_dist=col_dist)
      CALL dbcsr_create(U_ls, name="U_ls", dist=distribution, matrix_type=dbcsr_type_no_symmetry, &
                        row_blk_size=grid_blk, col_blk_size=col_blk)
      CALL dbcsr_distribution_release(distribution)
      CALL dbcsr_multiply("N", "N", 1.0_dp, ri_rs%mat_Z_lP, M_inverse_V, 0.0_dp, U_ls)
      CALL dbcsr_release(M_inverse_V)

      CALL timestop(handle)

   END SUBROUTINE potential_of_steep_functions

! **************************************************************************************************
!> \brief Matrix with one block column for each atom of a list, and block rows of grid points or of
!>        another list of atoms. Block column (row) of atom A: process column (row) MOD(A - 1, n) as
!>        for ϕ_μ(r_l)
!> \param ri_rs ϕ_μ(r_l)
!> \param col_atoms atoms of the columns
!> \param col_sizes number of columns of every atom
!> \param name name of the matrix
!> \param matrix the matrix, created here
!> \param row_atoms atoms of the rows, the grid points of ϕ_μ(r_l) if not present
!> \param row_sizes number of rows of every atom
! **************************************************************************************************
   SUBROUTINE create_matrix_of_atoms(ri_rs, col_atoms, col_sizes, name, matrix, row_atoms, &
                                     row_sizes)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: col_atoms, col_sizes
      CHARACTER(LEN=*), INTENT(IN)                       :: name
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: row_atoms, row_sizes

      INTEGER                                            :: npcols, nprows
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk, col_dist, grid_blk, grid_dist, &
                                                            row_blk, row_dist
      TYPE(dbcsr_distribution_type)                      :: distribution, distribution_phi

      CALL dbcsr_get_info(ri_rs%mat_phi_mu_l, distribution=distribution_phi, row_blk_size=grid_blk)
      CALL dbcsr_distribution_get(distribution_phi, row_dist=grid_dist, nprows=nprows, &
                                  npcols=npcols)
      ALLOCATE (col_blk(SIZE(col_atoms)), col_dist(SIZE(col_atoms)))
      col_blk(:) = col_sizes
      col_dist(:) = MOD(col_atoms - 1, npcols)
      IF (PRESENT(row_atoms)) THEN
         ALLOCATE (row_blk(SIZE(row_atoms)), row_dist(SIZE(row_atoms)))
         row_blk(:) = row_sizes
         row_dist(:) = MOD(row_atoms - 1, nprows)
      ELSE
         ALLOCATE (row_blk(SIZE(grid_blk)), row_dist(SIZE(grid_blk)))
         row_blk(:) = grid_blk
         row_dist(:) = grid_dist
      END IF
      CALL dbcsr_distribution_new(distribution, template=distribution_phi, row_dist=row_dist, &
                                  col_dist=col_dist)
      CALL dbcsr_create(matrix, name=name, dist=distribution, matrix_type=dbcsr_type_no_symmetry, &
                        row_blk_size=row_blk, col_blk_size=col_blk)
      CALL dbcsr_distribution_release(distribution)
      DEALLOCATE (col_blk, col_dist, row_blk, row_dist)

   END SUBROUTINE create_matrix_of_atoms

! **************************************************************************************************
!> \brief Adds a basis set to every element that has its RI functions, followed by its steep
!>        auxiliary functions S, for the two-centre integrals
!> \param qs_env ...
!> \param basis_set_RI RI functions of every element
!> \param basis_set_S the functions S of every element
!> \param eps_filter accuracy of the radii of the basis functions
!> \param n_RI_of_kind number of RI functions of every element
!> \param n_S_of_kind number of functions S of every element
! **************************************************************************************************
   SUBROUTINE register_ri_and_steep_functions(qs_env, basis_set_RI, basis_set_S, eps_filter, &
                                              n_RI_of_kind, n_S_of_kind)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set_RI, basis_set_S
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: n_RI_of_kind, n_S_of_kind

      INTEGER                                            :: ikind, n_cgf
      TYPE(gto_basis_set_type), POINTER                  :: basis, given_basis
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set)
      ALLOCATE (n_RI_of_kind(SIZE(basis_set_RI)), n_S_of_kind(SIZE(basis_set_RI)))
      DO ikind = 1, SIZE(basis_set_RI)
         CALL get_basis_from_container(qs_kind_set(ikind)%basis_sets, given_basis, &
                                       basis_type=basis_type_RI_and_S)
         IF (ASSOCIATED(given_basis)) THEN
            CALL cp_abort(__LOCATION__, &
                          "HF%RI_RS with an all-electron basis set does not use a "// &
                          "BASIS_SET "//basis_type_RI_and_S//"; please remove it from KIND.")
         END IF
         NULLIFY (basis)
         CALL copy_gto_basis_set(basis_set_RI(ikind)%gto_basis_set, basis)
         n_RI_of_kind(ikind) = basis%nsgf
         n_S_of_kind(ikind) = 0
         IF (ASSOCIATED(basis_set_S(ikind)%gto_basis_set)) THEN
            ASSOCIATE (basis_S => basis_set_S(ikind)%gto_basis_set)
               n_S_of_kind(ikind) = basis_S%nsgf
               n_cgf = basis%ncgf
               CALL combine_basis_sets(basis, basis_S)
               basis%norm_cgf(n_cgf + 1:) = basis_S%norm_cgf
            END ASSOCIATE
            CALL init_cphi_and_sphi(basis, lccon=.TRUE.)
         END IF
         CALL init_interaction_radii_orb_basis(basis, eps_filter)
         CALL add_basis_set_to_container(qs_kind_set(ikind)%basis_sets, basis, basis_type_RI_and_S)
      END DO

   END SUBROUTINE register_ri_and_steep_functions

! **************************************************************************************************
!> \brief Removes the basis sets of register_ri_and_steep_functions
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE remove_ri_and_steep_functions(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER                                            :: ikind
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set)
      DO ikind = 1, SIZE(qs_kind_set)
         CALL remove_basis_from_container(qs_kind_set(ikind)%basis_sets, &
                                          basis_type=basis_type_RI_and_S)
      END DO

   END SUBROUTINE remove_ri_and_steep_functions

! **************************************************************************************************
!> \brief Matrix E_iμ = δ_(ν_i)μ that selects the functions ν_i; rows after the last i are zero
!> \param functions the ν_i
!> \param n_rows number of rows
!> \param n_ao number of the μ
!> \param blacs_env process grid
!> \param E E_iμ, created here
! **************************************************************************************************
   SUBROUTINE create_selection_of_rows(functions, n_rows, n_ao, blacs_env, E)
      INTEGER, DIMENSION(:), INTENT(IN)                  :: functions
      INTEGER, INTENT(IN)                                :: n_rows, n_ao
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: E

      INTEGER                                            :: i
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct

      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=n_rows, ncol_global=n_ao)
      CALL cp_fm_create(E, fm_struct, set_zero=.TRUE.)
      CALL cp_fm_struct_release(fm_struct)
      DO i = 1, SIZE(functions)
         CALL cp_fm_set_element(E, i, functions(i), 1.0_dp)
      END DO

   END SUBROUTINE create_selection_of_rows

! **************************************************************************************************
!> \brief Coefficients of the diffuse parts, ψ_n = Σ_μ C_μn (v_μ + h_μ)
!> \param valence_aos atomic orbitals with a diffuse part
!> \param mo_coeff C_μn for all atomic orbitals on entry, for the valence_aos on exit
! **************************************************************************************************
   SUBROUTINE diffuse_parts_of_orbitals(valence_aos, mo_coeff)
      INTEGER, DIMENSION(:), INTENT(IN)                  :: valence_aos
      TYPE(cp_fm_type), INTENT(INOUT)                    :: mo_coeff

      INTEGER                                            :: n_ao, n_mo
      TYPE(cp_fm_type)                                   :: E, mo_valence

      CALL cp_fm_get_info(mo_coeff, nrow_global=n_ao, ncol_global=n_mo)
      IF (SIZE(valence_aos) == n_ao) RETURN
      CALL create_selection_of_rows(valence_aos, SIZE(valence_aos), n_ao, &
                                    mo_coeff%matrix_struct%context, E)
      CALL cp_fm_create(mo_valence, mo_coeff%matrix_struct, nrow=SIZE(valence_aos))
      CALL parallel_gemm("N", "N", SIZE(valence_aos), n_mo, n_ao, 1.0_dp, E, mo_coeff, 0.0_dp, &
                         mo_valence)
      CALL cp_fm_release(E)
      CALL cp_fm_release(mo_coeff)
      mo_coeff = mo_valence

   END SUBROUTINE diffuse_parts_of_orbitals

! **************************************************************************************************
!> \brief Density matrix of the diffuse parts and of the functions e = {a, λ} of the atoms with
!>        steep products,
!>
!>          P_νν' of the diffuse parts,   P_νe = Σ_μ P_νμ T_eμ,   P_ee' = Σ_μμ' T_eμ P_μμ' T_e'μ'
!> \param ri_rs ϕ_μ(r_l)
!> \param steep T_eμ
!> \param matrix_P P_μμ' of all atomic orbitals
!> \param P_vv P_νν' in the layout of the diffuse parts on the grid, created here
!> \param P_ve P_νe, created here
!> \param P_ee P_ee', created here
!> \param P_v_ao P_νμ for the diffuse parts ν and all atomic orbitals μ, created here
!> \param P_e_ao Σ_μ' T_eμ' P_μ'μ for all atomic orbitals μ, created here
! **************************************************************************************************
   SUBROUTINE density_matrix_of_steep_products(ri_rs, steep, matrix_P, P_vv, P_ve, P_ee, P_v_ao, &
                                               P_e_ao)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_P
      TYPE(dbcsr_type), INTENT(OUT)                      :: P_vv, P_ve, P_ee
      TYPE(dbcsr_type), INTENT(OUT), OPTIONAL            :: P_v_ao, P_e_ao

      CHARACTER(LEN=*), PARAMETER :: routineN = 'density_matrix_of_steep_products'

      INTEGER                                            :: handle, i, n, n_ao, n_valence
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_ao, atoms, n_ao_of_atom, n_e
      TYPE(cp_fm_type)                                   :: P, TP, TPT

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(steep%T, nrow_global=n, ncol_global=n_ao)
      CALL create_fm_from_dbcsr(matrix_P, steep%T%matrix_struct%context, P)
      CALL cp_fm_create(TP, steep%T%matrix_struct)
      CALL parallel_gemm("N", "N", n, n_ao, n_ao, 1.0_dp, steep%T, P, 0.0_dp, TP)
      CALL cp_fm_release(P)
      CALL cp_fm_create(TPT, steep%T%matrix_struct, ncol=n)
      CALL parallel_gemm("N", "T", n, n, n_ao, 1.0_dp, TP, steep%T, 0.0_dp, TPT)
      n_valence = SIZE(steep%valence_aos)
      IF (PRESENT(P_v_ao) .AND. PRESENT(P_e_ao)) THEN
         ALLOCATE (atoms, SOURCE=[(i, i=1, ri_rs%n_atom)])
         CALL atoms_of_functions(ri_rs, steep%basis_set_AO_mean, atom_of_ao)
         ALLOCATE (n_ao_of_atom, SOURCE=[(COUNT(atom_of_ao == i), i=1, ri_rs%n_atom)])
         ALLOCATE (n_e(SIZE(steep%atoms)))
         n_e(:) = [(steep%atoms(i)%n_a + SIZE(steep%atoms(i)%steep_aos), i=1, SIZE(steep%atoms))]
         CALL create_matrix_of_atoms(ri_rs, atoms, n_ao_of_atom, "P_v_ao", P_v_ao, &
                                     row_atoms=atoms, row_sizes=ri_rs%sizes_AO)
         CALL create_matrix_of_atoms(ri_rs, atoms, n_ao_of_atom, "P_e_ao", P_e_ao, &
                                     row_atoms=steep%atoms(:)%atom, row_sizes=n_e)
         CALL copy_submatrix_to_dbcsr(TP, 1, 1, P_v_ao)
         CALL copy_submatrix_to_dbcsr(TP, n_valence + 1, 1, P_e_ao)
      END IF
      CALL cp_fm_release(TP)

      CALL create_ao_matrix_in_phi_layout(ri_rs, P_vv, "P_vv")
      CALL create_matrices_of_e(ri_rs, steep, P_ve, P_ee)
      CALL copy_submatrix_to_dbcsr(TPT, 1, 1, P_vv)
      CALL copy_submatrix_to_dbcsr(TPT, 1, n_valence + 1, P_ve)
      CALL copy_submatrix_to_dbcsr(TPT, n_valence + 1, n_valence + 1, P_ee)
      CALL cp_fm_release(TPT)

      CALL timestop(handle)

   END SUBROUTINE density_matrix_of_steep_products

! **************************************************************************************************
!> \brief Creates two matrices A_νe and B_ee' for the diffuse parts ν and the functions e = {a, λ}
!>        of the atoms with steep products
!> \param ri_rs ϕ_μ(r_l)
!> \param steep the atoms
!> \param matrix_ve A_νe
!> \param matrix_ee B_ee'
! **************************************************************************************************
   SUBROUTINE create_matrices_of_e(ri_rs, steep, matrix_ve, matrix_ee)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix_ve, matrix_ee

      INTEGER                                            :: i
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_e

      ALLOCATE (n_e(SIZE(steep%atoms)))
      n_e(:) = [(steep%atoms(i)%n_a + SIZE(steep%atoms(i)%steep_aos), i=1, SIZE(steep%atoms))]
      CALL create_matrix_of_atoms(ri_rs, steep%atoms(:)%atom, n_e, "ve", matrix_ve, &
                                  row_atoms=[(i, i=1, ri_rs%n_atom)], row_sizes=ri_rs%sizes_AO)
      CALL create_matrix_of_atoms(ri_rs, steep%atoms(:)%atom, n_e, "ee", matrix_ee, &
                                  row_atoms=steep%atoms(:)%atom, row_sizes=n_e)

   END SUBROUTINE create_matrices_of_e

! **************************************************************************************************
!> \brief Copies the part of a distributed matrix that begins at an element to a sparse matrix
!> \param fm the distributed matrix
!> \param first_row row of the first element
!> \param first_col column of the first element
!> \param matrix the sparse matrix, created by the caller
! **************************************************************************************************
   SUBROUTINE copy_submatrix_to_dbcsr(fm, first_row, first_col, matrix)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm
      INTEGER, INTENT(IN)                                :: first_row, first_col
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      INTEGER                                            :: n_cols, n_rows
      TYPE(cp_fm_type)                                   :: part

      CALL dbcsr_get_info(matrix, nfullrows_total=n_rows, nfullcols_total=n_cols)
      CALL cp_fm_create(part, fm%matrix_struct, nrow=n_rows, ncol=n_cols)
      CALL cp_fm_to_fm_submat_general(fm, part, n_rows, n_cols, first_row, first_col, 1, 1, &
                                      fm%matrix_struct%context)
      CALL copy_fm_to_dbcsr(part, matrix, keep_sparsity=.FALSE.)
      CALL cp_fm_release(part)

   END SUBROUTINE copy_submatrix_to_dbcsr

! **************************************************************************************************
!> \brief Exchange matrix of all atomic orbitals: the RI-RS exchange matrix of the diffuse parts
!>        plus the products with a steep part. With B^s_aλ = B^s_λa = X^s_aλ for the functions e =
!>        {a, λ} of one atom,
!>
!>          K_νe  = 2 f Σ_l v_ν(r_l) F_le,   F_le = Σ_e'(s) U_ls B^s_ee' ρ_le',
!>          ρ_le  = Σ_ν v_ν(r_l) P_νe,
!>          K_ee' = f Σ_ss' Σ_gg' B^s_eg W_ss' B^s'_e'g' P_gg'.
!>
!>        The factor 2 of K_νe stands for K_νe and K_eν = 0 together (symmetrised sum in the module
!>        header).
!> \param ri_rs v_ν(r_l)
!> \param steep ...
!> \param P_ve P_νe, released here
!> \param P_ee P_ee', released here
!> \param factor f
!> \param template a matrix of all atomic orbitals in the layout of the SCF
!> \param matrix_K exchange matrix of the diffuse parts; on exit K_μμ' of all atomic orbitals,
!>        without symmetry, in the layout of template
! **************************************************************************************************
   SUBROUTINE add_exchange_of_steep_products(ri_rs, steep, P_ve, P_ee, factor, template, matrix_K)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(INOUT)                    :: P_ve, P_ee
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(dbcsr_type), INTENT(IN)                       :: template
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_K

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_exchange_of_steep_products'

      INTEGER                                            :: handle
      TYPE(dbcsr_type)                                   :: F, K_ee, K_ve, rho

      CALL timeset(routineN, handle)

      CALL create_matrices_of_e(ri_rs, steep, K_ve, K_ee)

      ! ρ_le = Σ_ν v_ν(r_l) P_νe
      CALL create_grid_matrix_of_e(ri_rs, steep, rho)
      CALL dbcsr_multiply("N", "N", 1.0_dp, ri_rs%mat_phi_mu_l, P_ve, 0.0_dp, rho)

      ! F_le = Σ_e's U_ls B^s_ee' ρ_le'
      CALL potential_times_density_on_grid(steep, rho, F)

      ! K_νe = 2 f Σ_l v_ν(r_l) F_le
      CALL dbcsr_multiply("T", "N", 2.0_dp*factor, ri_rs%mat_phi_mu_l, F, 0.0_dp, K_ve)

      ! K_ee' = f Σ_ss' Σ_gg' B^s_eg W_ss' B^s'_e'g' P_gg'
      CALL exchange_of_two_steep_products(steep, P_ee, factor, K_ee)

      ! K_μμ' = Σ T K T of K_νν', K_νe and K_ee'
      CALL exchange_matrix_of_all_aos(steep, K_ve, K_ee, template, matrix_K)

      CALL dbcsr_release(P_ve)
      CALL dbcsr_release(P_ee)
      CALL dbcsr_release(rho)
      CALL dbcsr_release(F)
      CALL dbcsr_release(K_ve)
      CALL dbcsr_release(K_ee)

      CALL timestop(handle)

   END SUBROUTINE add_exchange_of_steep_products

! **************************************************************************************************
!> \brief Creates a matrix A_le for the grid points l and the functions e = {a, λ} of the atoms with
!>        steep products
!> \param ri_rs ϕ_μ(r_l)
!> \param steep the atoms
!> \param matrix A_le
! **************************************************************************************************
   SUBROUTINE create_grid_matrix_of_e(ri_rs, steep, matrix)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix

      INTEGER                                            :: i

      CALL create_matrix_of_atoms(ri_rs, steep%atoms(:)%atom, &
                                  [(steep%atoms(i)%n_a + SIZE(steep%atoms(i)%steep_aos), &
                                    i=1, SIZE(steep%atoms))], "le", matrix)

   END SUBROUTINE create_grid_matrix_of_e

! **************************************************************************************************
!> \brief F_la = Σ_λ N_laλ ρ_lλ and F_lλ = Σ_a N_laλ ρ_la with N_laλ = Σ_s U_ls X^s_aλ for every
!>        atom with steep products
!> \param steep U_ls and X^s_aλ
!> \param rho ρ_le
!> \param F F_le, created here
! **************************************************************************************************
   SUBROUTINE potential_times_density_on_grid(steep, rho, F)
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(IN)                       :: rho
      TYPE(dbcsr_type), INTENT(OUT)                      :: F

      CHARACTER(LEN=*), PARAMETER :: routineN = 'potential_times_density_on_grid'

      INTEGER                                            :: a, handle, i_block, lambda, n_a, &
                                                            n_blocks, n_l, n_steep
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: col, row
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: N
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: F_block, rho_block, U_block

      CALL timeset(routineN, handle)

      CALL blocks_of_this_rank(rho, row, col, rho_block)
      CALL dbcsr_copy(F, rho)
      CALL dbcsr_set(F, 0.0_dp)
      CALL writable_blocks_at(F, row, col, F_block)
      CALL blocks_at(steep%potential_on_grid, row, col, U_block)
      n_blocks = SIZE(row)

!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
!$OMP    PRIVATE(A, i_block, lambda, N, n_a, n_l, n_steep) &
!$OMP    SHARED(col, F_block, n_blocks, rho_block, steep, U_block)
      DO i_block = 1, n_blocks
         IF (.NOT. ASSOCIATED(U_block(i_block)%array)) CYCLE
         ASSOCIATE (atom => steep%atoms(col(i_block)), U => U_block(i_block)%array, &
                    rho_l => rho_block(i_block)%array, F_l => F_block(i_block)%array)
            n_l = SIZE(U, 1)
            n_a = atom%n_a
            n_steep = SIZE(atom%steep_aos)
            ALLOCATE (N(n_l, n_a, n_steep))
            CALL dgemm("N", "N", n_l, n_a*n_steep, atom%n_fit, 1.0_dp, U, n_l, atom%X, atom%n_fit, &
                       0.0_dp, N, n_l)
            DO lambda = 1, n_steep
               DO a = 1, n_a
                  F_l(:, a) = F_l(:, a) + N(:, a, lambda)*rho_l(:, n_a + lambda)
                  F_l(:, n_a + lambda) = F_l(:, n_a + lambda) + N(:, a, lambda)*rho_l(:, a)
               END DO
            END DO
            DEALLOCATE (N)
         END ASSOCIATE
      END DO
!$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE potential_times_density_on_grid

! **************************************************************************************************
!> \brief K_ee' = f Σ_ss' Σ_gg' B^s_eg W_ss' B^s'_e'g' P_gg' for all pairs of atoms with steep
!>        products, B^s_aλ = B^s_λa = X^s_aλ
!> \param steep W_ss' and X^s_aλ
!> \param P_ee P_ee'
!> \param factor f
!> \param K_ee K_ee', created by the caller
! **************************************************************************************************
   SUBROUTINE exchange_of_two_steep_products(steep, P_ee, factor, K_ee)
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(IN)                       :: P_ee
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(dbcsr_type), INTENT(INOUT)                    :: K_ee

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_of_two_steep_products'

      INTEGER                                            :: handle, i_block, n_blocks
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: col, row
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: K_block, P_block, W_block

      CALL timeset(routineN, handle)

      CALL blocks_of_this_rank(P_ee, row, col, P_block)
      CALL dbcsr_copy(K_ee, P_ee)
      CALL dbcsr_set(K_ee, 0.0_dp)
      CALL writable_blocks_at(K_ee, row, col, K_block)
      CALL blocks_at(steep%interaction, row, col, W_block)
      n_blocks = SIZE(row)

!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) PRIVATE(i_block) &
!$OMP    SHARED(col, factor, K_block, n_blocks, P_block, row, steep, W_block)
      DO i_block = 1, n_blocks
         IF (.NOT. ASSOCIATED(W_block(i_block)%array)) CYCLE
         CALL add_exchange_of_two_atoms(steep%atoms(row(i_block)), steep%atoms(col(i_block)), &
                                        W_block(i_block)%array, P_block(i_block)%array, factor, &
                                        K_block(i_block)%array)
      END DO
!$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE exchange_of_two_steep_products

! **************************************************************************************************
!> \brief Adds to K_ee' for the e of one atom i and the e' of one atom j
!>
!>          f Σ_s Σ_g' Y^s_eg' (W B)^s_g'e',   Y^s_eg' = Σ_g B^s_eg P_gg',
!>          (W B)^s_bσ = Σ_s' W_ss' X^s'_bσ
!> \param atom_i ...
!> \param atom_j ...
!> \param W W_ss'
!> \param P P_ee'
!> \param factor f
!> \param K K_ee'
! **************************************************************************************************
   SUBROUTINE add_exchange_of_two_atoms(atom_i, atom_j, W, P, factor, K)
      TYPE(steep_products_of_atom_type), INTENT(IN)      :: atom_i, atom_j
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: W, P
      REAL(KIND=dp), INTENT(IN)                          :: factor
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: K

      INTEGER                                            :: b, n_a, n_b, n_ei, n_ej, n_s, sigma
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: W_X, W_X_b, Y

      n_a = atom_i%n_a
      n_b = atom_j%n_a
      n_s = atom_i%n_fit
      n_ei = SIZE(P, 1)
      n_ej = SIZE(P, 2)

      ! (W X)^s_bσ, W_X_b has the index b last
      ALLOCATE (W_X(n_s, n_b, n_ej - n_b), W_X_b(n_s, n_ej - n_b, n_b))
      CALL dgemm("N", "N", n_s, n_b*(n_ej - n_b), atom_j%n_fit, 1.0_dp, W, SIZE(W, 1), atom_j%X, &
                 atom_j%n_fit, 0.0_dp, W_X, n_s)
      DO sigma = 1, n_ej - n_b
         W_X_b(:, sigma, :) = W_X(:, :, sigma)
      END DO
      CALL products_with_density_matrix(atom_i, P, Y)

      ! K_eb with g' = σ and K_eσ with g' = b
      DO sigma = 1, n_ej - n_b
         CALL dgemm("T", "N", n_ei, n_b, n_s, factor, Y(1, 1, n_b + sigma), n_s, &
                    W_X(1, 1, sigma), n_s, &
                    1.0_dp, K, SIZE(K, 1))
      END DO
      DO b = 1, n_b
         CALL dgemm("T", "N", n_ei, n_ej - n_b, n_s, factor, Y(1, 1, b), n_s, W_X_b(1, 1, b), n_s, &
                    1.0_dp, K(:, n_b + 1:), SIZE(K, 1))
      END DO

   END SUBROUTINE add_exchange_of_two_atoms

! **************************************************************************************************
!> \brief Y^s_ag' = Σ_λ X^s_aλ P_λg' and Y^s_λg' = Σ_a X^s_aλ P_ag' for one atom
!> \param atom X^s_aλ
!> \param P P_gg' for the functions g = {a, λ} of the atom
!> \param Y Y^s_eg' as (s, e, g')
! **************************************************************************************************
   SUBROUTINE products_with_density_matrix(atom, P, Y)
      TYPE(steep_products_of_atom_type), INTENT(IN)      :: atom
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: P
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: Y

      INTEGER                                            :: g, lambda, n_a, n_e, n_s

      n_a = atom%n_a
      n_e = SIZE(P, 1)
      n_s = atom%n_fit
      ALLOCATE (Y(n_s, n_e, SIZE(P, 2)))
      DO g = 1, SIZE(P, 2)
         CALL dgemv("N", n_s*n_a, n_e - n_a, 1.0_dp, atom%X, n_s*n_a, P(n_a + 1:, g), 1, 0.0_dp, &
                    Y(1, 1, g), 1)
      END DO
      DO lambda = 1, n_e - n_a
         CALL dgemm("N", "N", n_s, SIZE(P, 2), n_a, 1.0_dp, atom%X(1, 1, lambda), n_s, P, &
                    SIZE(P, 1), 0.0_dp, Y(1, n_a + lambda, 1), n_s*n_e)
      END DO

   END SUBROUTINE products_with_density_matrix

! **************************************************************************************************
!> \brief Rows, columns and elements of all blocks of a matrix on this rank
!> \param matrix ...
!> \param row row of every block
!> \param col column of every block
!> \param blocks elements of every block, not a copy
! **************************************************************************************************
   SUBROUTINE blocks_of_this_rank(matrix, row, col, blocks)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: row, col
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: blocks

      INTEGER                                            :: i
      TYPE(dbcsr_iterator_type)                          :: iterator

      ALLOCATE (row(dbcsr_get_num_blocks(matrix)), col(dbcsr_get_num_blocks(matrix)), &
                blocks(dbcsr_get_num_blocks(matrix)))
      i = 0
      CALL dbcsr_iterator_readonly_start(iterator, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iterator))
         i = i + 1
         CALL dbcsr_iterator_next_block(iterator, row(i), col(i), blocks(i)%array)
      END DO
      CALL dbcsr_iterator_stop(iterator)

   END SUBROUTINE blocks_of_this_rank

! **************************************************************************************************
!> \brief Elements of the blocks of a matrix on this rank with given rows and columns
!> \param matrix ...
!> \param row row of every block
!> \param col column of every block
!> \param blocks elements of every block, not a copy and not to be changed; not associated if the
!>        matrix has no such block
! **************************************************************************************************
   SUBROUTINE blocks_at(matrix, row, col, blocks)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      INTEGER, DIMENSION(:), INTENT(IN)                  :: row, col
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: blocks

      INTEGER                                            :: i
      LOGICAL                                            :: found

      ALLOCATE (blocks(SIZE(row)))
      DO i = 1, SIZE(row)
         CALL dbcsr_get_readonly_block_p(matrix, row(i), col(i), blocks(i)%array, found)
         IF (.NOT. found) NULLIFY (blocks(i)%array)
      END DO

   END SUBROUTINE blocks_at

! **************************************************************************************************
!> \brief Like blocks_at, for blocks that are changed
!> \param matrix ...
!> \param row row of every block
!> \param col column of every block
!> \param blocks elements of every block, not a copy; not associated if the matrix has no such block
! **************************************************************************************************
   SUBROUTINE writable_blocks_at(matrix, row, col, blocks)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      INTEGER, DIMENSION(:), INTENT(IN)                  :: row, col
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: blocks

      INTEGER                                            :: i
      LOGICAL                                            :: found

      ALLOCATE (blocks(SIZE(row)))
      DO i = 1, SIZE(row)
         CALL dbcsr_get_block_p(matrix, row(i), col(i), blocks(i)%array, found)
         IF (.NOT. found) NULLIFY (blocks(i)%array)
      END DO

   END SUBROUTINE writable_blocks_at

! **************************************************************************************************
!> \brief K_μμ' = ½ Σ (T_iμ M_ii' T_i'μ' + μ ↔ μ') for M = [K_νν', K_νe; 0, K_ee']
!> \param steep T
!> \param K_ve K_νe, with the factor 2
!> \param K_ee K_ee'
!> \param template a matrix of all atomic orbitals in the layout of the SCF
!> \param matrix_K K_νν' of the diffuse parts; on exit K_μμ'
! **************************************************************************************************
   SUBROUTINE exchange_matrix_of_all_aos(steep, K_ve, K_ee, template, matrix_K)
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(IN)                       :: K_ve, K_ee, template
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_K

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_matrix_of_all_aos'

      INTEGER                                            :: handle, n, n_ao, n_valence
      TYPE(cp_fm_type)                                   :: K, K_transposed, M, MT

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(steep%T, nrow_global=n, ncol_global=n_ao)
      n_valence = SIZE(steep%valence_aos)
      CALL cp_fm_create(M, steep%T%matrix_struct, ncol=n, set_zero=.TRUE.)
      CALL copy_dbcsr_to_submatrix(matrix_K, 1, 1, M)
      CALL copy_dbcsr_to_submatrix(K_ve, 1, n_valence + 1, M)
      CALL copy_dbcsr_to_submatrix(K_ee, n_valence + 1, n_valence + 1, M)
      CALL cp_fm_create(MT, steep%T%matrix_struct)
      CALL parallel_gemm("N", "N", n, n_ao, n, 1.0_dp, M, steep%T, 0.0_dp, MT)
      CALL cp_fm_release(M)
      CALL cp_fm_create(K, steep%T%matrix_struct, nrow=n_ao)
      CALL parallel_gemm("T", "N", n_ao, n_ao, n, 1.0_dp, steep%T, MT, 0.0_dp, K)
      CALL cp_fm_release(MT)
      CALL cp_fm_create(K_transposed, K%matrix_struct)
      CALL cp_fm_transpose(K, K_transposed)
      CALL cp_fm_scale_and_add(0.5_dp, K, 0.5_dp, K_transposed)
      CALL dbcsr_release(matrix_K)
      CALL dbcsr_create(matrix_K, name="K", template=template, matrix_type=dbcsr_type_no_symmetry)
      CALL copy_fm_to_dbcsr(K, matrix_K, keep_sparsity=.FALSE.)
      CALL cp_fm_release(K)
      CALL cp_fm_release(K_transposed)

      CALL timestop(handle)

   END SUBROUTINE exchange_matrix_of_all_aos

! **************************************************************************************************
!> \brief Copies a sparse matrix to the part of a distributed matrix that begins at an element
!> \param matrix the sparse matrix
!> \param first_row row of the first element
!> \param first_col column of the first element
!> \param fm the distributed matrix
! **************************************************************************************************
   SUBROUTINE copy_dbcsr_to_submatrix(matrix, first_row, first_col, fm)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      INTEGER, INTENT(IN)                                :: first_row, first_col
      TYPE(cp_fm_type), INTENT(IN)                       :: fm

      INTEGER                                            :: n_cols, n_rows
      TYPE(cp_fm_type)                                   :: part

      CALL create_fm_from_dbcsr(matrix, fm%matrix_struct%context, part)
      CALL cp_fm_get_info(part, nrow_global=n_rows, ncol_global=n_cols)
      CALL cp_fm_to_fm_submat_general(part, fm, n_rows, n_cols, 1, 1, first_row, first_col, &
                                      fm%matrix_struct%context)
      CALL cp_fm_release(part)

   END SUBROUTINE copy_dbcsr_to_submatrix

END MODULE ri_rs_steep_products
