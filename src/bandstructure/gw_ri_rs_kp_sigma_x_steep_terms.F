!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief All-electron periodic RI-RS GW (GW%FROZEN_CORE_BELOW_VBM): the terms of the exchange
!>        self-energy Σˣ_n(k) with a steep (core) AO function.
!>
!>        The AO basis is the union of the steep functions of the atoms (core basis, exponents above
!>        GW%SEPARATE_CORE_VALENCE_BASIS) and the valence basis. The exchange between the valence
!>        parts of the bands is
!>        computed with RI-RS in compute_Sigma_x_from_V; every pair density with a steep function of
!>        atom a interacts with the other atoms through compensation Gaussians on a
!>        (compensation_gaussians_of_atoms) and with itself and the valence functions near a on a
!>        radial grid around a (add_sigma_x_of_steep_functions). In χ of RPA the core part of the
!>        pair densities is a Coulomb fit with many compensation Gaussians per (a, l, m)
!>        (compensation_rows_of_bands).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE gw_ri_rs_kp_sigma_x_steep_terms
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_all_atoms
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE cp_cfm_types,                    ONLY: cp_cfm_get_submatrix
   USE kinds,                           ONLY: dp
   USE kpoint_coulomb_2c,               ONLY: gaussian_basis_fourier
   USE lebedev,                         ONLY: get_number_of_lebedev_grid,&
                                              init_lebedev_grids,&
                                              lebedev_grid
   USE mathconstants,                   ONLY: fourpi,&
                                              gaussi,&
                                              pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: diamat_all,&
                                              gauss_legendre,&
                                              inv_3x3
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE ri_rs_api,                       ONLY: evaluate_ao_basis_on_grid,&
                                              mo_coefficients_of_rank
   USE spherical_harmonics,             ONLY: y_lm

!$ USE omp_lib, ONLY: omp_get_max_threads
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_kp_sigma_x_steep_terms'

   PUBLIC :: add_sigma_x_of_steep_functions, bloch_sums_of_cells, compensation_gaussians_of_atoms, &
             compensation_rows_of_bands, coulomb_of_compensation_gaussians, &
             coulomb_of_ri_functions_and_compensation_gaussians, fit_gaussian_set

   ! sets of compensation Gaussians of compensation_gaussians_of_atoms
   INTEGER, PARAMETER                                   :: smooth_gaussian_set = 1, fit_gaussian_set = 2, &
                                                           exchange_gaussian_set = 3

   ! one-centre expansion around the atoms: angular momenta l <= l_one_centre, radial grid points
   INTEGER, PARAMETER, PRIVATE                          :: l_one_centre = 6, n_radial_one_centre = 250
   ! smooth compensation Gaussians: exponent η_a = smooth_exponent_times_distance²/d_a² (d_a distance
   ! of atom a to the nearest other atom or image), so that they do not overlap
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: smooth_exponent_times_distance2 = 60.0_dp
   ! fit of the core pair densities in χ: even-tempered exponents with this ratio
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: fit_exponent_ratio = SQRT(2.0_dp)
   ! compensation Gaussians ĝ of Σˣ: exponent β_a = exchange_exponent_over_alpha_min × smallest steep exponent of a
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: exchange_exponent_over_alpha_min = 4.0_dp
   ! quadrature of (ρᵛ|ĝ - ŝ) in Σˣ: Gauss-Legendre radial points, Lebedev grid exact up to this l
   INTEGER, PARAMETER, PRIVATE                          :: n_radial_atom_grid = 50, l_angular_atom_grid = 25

CONTAINS

! **************************************************************************************************
!> \brief Adds to the RI-RS exchange of the valence functions all terms of Σˣ_n(k) with a steep
!>        (core)
!>        AO function, from the density matrix of all occupied bands, P(k') = Σ_m C_m(k') C_m(k')†.
!>
!>        A pair density ρ = ψ*_mk' ψ_nk is ρᵛ + Σ_a ρˢ_a: ρᵛ has two valence functions, ρˢ_a at
!>        least one steep function of atom a. ρˢ_a is split into compensation Gaussians
!>        ĝ_a = Σ_c Q^c g_c (exchange set of compensation_gaussians_of_atoms, c = (a, l <= l_a, m)) with
!>        the multipoles Q^c = ∫ r^l Y_lm ρˢ_a, and the remainder ρˢ_a - ĝ_a without multipoles up to
!>        l_a. With
!>        ρ̃ = ρᵛ + Σ_a ĝ_a,
!>
!>           (ρ|ρ) = (ρᵛ|ρᵛ) + 2 Re (ρᵛ|ĝ) + (ĝ|ĝ) + Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a].
!>
!>        (ρᵛ|ρᵛ): RI-RS, compute_Sigma_x_from_V. Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a]:
!>        one_centre_exchange_and_multipoles.
!>        (ĝ|ĝ): compensation_compensation_exchange. 2 Re (ρᵛ|ĝ): valence_compensation_exchange.
!> \param bs_env ...
!> \param potential_of_compensation W_lc(q): grid point l of this rank, smooth compensation Gaussian
!>        c, q of the mesh
!> \param first_own_point first grid point l of this rank
!> \param sigma_x_bands Σˣ_n(k) of the RI-RS exchange of the valence functions; the terms with steep
!>        functions are added
! **************************************************************************************************
   SUBROUTINE add_sigma_x_of_steep_functions(bs_env, potential_of_compensation, first_own_point, &
                                             sigma_x_bands)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN) :: potential_of_compensation(:, :, :)
      INTEGER, INTENT(IN)                                :: first_own_point
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_x_bands(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_sigma_x_of_steep_functions'

      COMPLEX(KIND=dp), ALLOCATABLE :: atom_grid_potential(:, :, :), coeff(:, :), &
         coeff_occ(:, :, :), coulomb_mesh(:, :, :), multipole_occ(:, :, :), &
         multipole_own(:, :, :), own_coeff(:, :, :, :)
      INTEGER                                            :: c, cell(3), handle, i_atom, i_gamma, &
                                                            ispin, j_kp, mesh(3), n_ao, n_atom, &
                                                            n_ch, n_comp, n_kp, n_kp_scf, n_occ, &
                                                            n_own
      INTEGER, ALLOCATABLE                               :: ch_ao(:), ch_comp(:), ch_hard(:), &
                                                            exchange_atom(:), exchange_lm(:), &
                                                            hard_aos(:), smooth_atom(:), &
                                                            smooth_lm(:)
      REAL(KIND=dp)                                      :: madelung
      REAL(KIND=dp), ALLOCATABLE                         :: atom_grid_points(:, :), &
                                                            exchange_exponent(:), &
                                                            sigma_parts(:, :, :), &
                                                            smooth_exponent(:)
      TYPE(mp_para_env_type), POINTER                    :: env
      REAL(KIND=dp) :: atom_positions(3, bs_env%n_atom)

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_atom = bs_env%n_atom
      n_ao = bs_env%n_ao
      CALL compensation_gaussians_of_atoms(bs_env, exchange_gaussian_set, exchange_atom, exchange_lm, &
                                           exchange_exponent)
      CALL compensation_gaussians_of_atoms(bs_env, smooth_gaussian_set, smooth_atom, smooth_lm, smooth_exponent)
      ! W_lc of the smooth set has the columns c of ĝ
      CPASSERT(ALL(exchange_atom == smooth_atom))
      CPASSERT(ALL(exchange_lm == smooth_lm))
      n_comp = SIZE(exchange_atom)
      n_kp = bs_env%kpoints_DOS%nkp
      n_kp_scf = bs_env%nkp_scf_desymm
      DO i_atom = 1, n_atom
         atom_positions(:, i_atom) = pbc(bs_env%ri_rs%particle_set(i_atom)%r, bs_env%ri_rs%cell)
      END DO
      madelung = madelung_constant_of_bvk_supercell(bs_env)

      CALL pairs_of_compensation_gaussians_and_steep_functions(bs_env, exchange_atom, hard_aos, ch_ao, ch_comp, &
                                                               ch_hard)
      ! 2 Re (ρᵛ|ĝ) without the RI-RS fit of ρᵛ: (ρᵛ|ŝ) of the smooth set ŝ by RI-RS (ŝ is as smooth as
      ! the valence functions) plus (ρᵛ|ĝ - ŝ) by quadrature on grids around the atoms (ĝ - ŝ has no
      ! multipole, its potential vanishes outside a sphere), with ψᵛ evaluated at the grid points
      CALL atom_grids_in_potential_of_exchange_minus_smooth(bs_env, atom_positions, exchange_atom, exchange_lm, &
                                                            exchange_exponent, smooth_exponent, &
                                                            atom_grid_points, atom_grid_potential)
      n_ch = SIZE(ch_ao)

      CALL mo_coefficients_of_rank(bs_env%para_env, bs_env%cfm_mo_coeff_kp, own_coeff)
      n_own = SIZE(own_coeff, 3)
      ALLOCATE (coeff(n_ao, n_ao), sigma_parts(n_ao, n_kp, 4), multipole_own(n_ch, n_ao, n_own))

      ! Coulomb matrix of the compensation Gaussians at q = k - k' of the k mesh: q = R/N on the
      ! Γ-centred
      ! mesh also for even N (the k mesh itself is shifted then), stored at the class of R
      mesh = bs_env%kpoints_scf_desymm%nkp_grid
      CPASSERT(PRODUCT(mesh) == n_kp_scf)
      ALLOCATE (coulomb_mesh(n_comp, n_comp, n_kp_scf))
      coulomb_mesh = z_zero
      DO c = 1, n_kp_scf
         IF (MODULO(c, env%num_pe) /= env%mepos) CYCLE
         cell = [MODULO(c - 1, mesh(1)), MODULO((c - 1)/mesh(1), mesh(2)), &
                 (c - 1)/(mesh(1)*mesh(2))]
         CALL coulomb_of_compensation_gaussians_at_q(bs_env, atom_positions, REAL(cell, dp)/REAL(mesh, dp), &
                                                     exchange_atom, exchange_lm, exchange_exponent, &
                                                     smooth_atom, smooth_lm, smooth_exponent, coulomb_mesh(:, :, c))
      END DO
      CALL env%sum(coulomb_mesh)

      i_gamma = gamma_index_of_kpoints_DOS(bs_env)
      IF (bs_env%unit_nr > 0 .AND. i_gamma > 0) THEN
         n_occ = bs_env%n_occ(1)
         WRITE (bs_env%unit_nr, &
                '(T2,A,T61,2F10.3)') 'Σˣ valence basis (RI-RS), VBM and CBM at Γ (eV):', &
            sigma_x_bands(n_occ:n_occ + 1, i_gamma, 1)*evolt
      END IF
      DO ispin = 1, bs_env%n_spin
         n_occ = bs_env%n_occ(ispin)
         sigma_parts = 0.0_dp
         multipole_own = z_zero
         ALLOCATE (coeff_occ(n_ao, n_occ, n_kp_scf), multipole_occ(n_ch, n_occ, n_kp_scf))
         multipole_occ = z_zero
         DO j_kp = 1, n_kp_scf
            CALL cp_cfm_get_submatrix(bs_env%cfm_mo_coeff_kp(j_kp, ispin), coeff)
            coeff_occ(:, :, j_kp) = coeff(:, 1:n_occ)
         END DO

         CALL one_centre_exchange_and_multipoles(bs_env, atom_positions, &
                                                 own_coeff(:, :, :, ispin), coeff_occ, exchange_atom, &
                                                 exchange_lm, exchange_exponent, ch_ao, &
                                                 ch_comp, sigma_parts(:, :, 1), multipole_occ, &
                                                 multipole_own)
         CALL env%sum(multipole_occ)
         CALL compensation_compensation_exchange(bs_env, atom_positions, madelung, exchange_atom, &
                                                 exchange_lm, exchange_exponent, smooth_atom, &
                                                 smooth_lm, smooth_exponent, &
                                                 own_coeff(:, :, :, ispin), coeff_occ, &
                                                 multipole_occ, multipole_own, hard_aos, ch_ao, &
                                                 ch_comp, ch_hard, coulomb_mesh, &
                                                 sigma_parts(:, :, 2), sigma_parts(:, :, 4))
         CALL valence_compensation_exchange(bs_env, bs_env%ri_rs%grid_points(:, first_own_point: &
                                                                             first_own_point + &
                                                                             SIZE(potential_of_compensation, 1) - 1), &
                                            potential_of_compensation, own_coeff(:, :, :, ispin), coeff_occ, &
                                            multipole_occ, multipole_own, hard_aos, ch_comp, ch_hard, &
                                            sigma_parts(:, :, 3))
         CALL valence_compensation_exchange(bs_env, atom_grid_points, atom_grid_potential, &
                                            own_coeff(:, :, :, ispin), coeff_occ, &
                                            multipole_occ, multipole_own, hard_aos, ch_comp, ch_hard, &
                                            sigma_parts(:, :, 3))
         DEALLOCATE (coeff_occ, multipole_occ)

         CALL env%sum(sigma_parts)
         sigma_x_bands(:, :, ispin) = sigma_x_bands(:, :, ispin) + SUM(sigma_parts, DIM=3)

         IF (bs_env%unit_nr > 0 .AND. i_gamma > 0 .AND. ispin == 1) THEN
            WRITE (bs_env%unit_nr, &
                   '(T2,A,T61,2F10.3)') 'Σˣ steep functions, one-centre, VBM, CBM at Γ (eV):', &
               sigma_parts(n_occ:n_occ + 1, i_gamma, 1)*evolt
            WRITE (bs_env%unit_nr, &
                   '(T2,A,T61,2F10.3)') 'Σˣ steep functions, (ĝ|ĝ), VBM, CBM at Γ (eV):', &
               sigma_parts(n_occ:n_occ + 1, i_gamma, 2)*evolt
            WRITE (bs_env%unit_nr, &
                   '(T2,A,T61,2F10.3)') 'Σˣ steep functions, 2Re(ρᵛ|ĝ), VBM, CBM at Γ (eV):', &
               sigma_parts(n_occ:n_occ + 1, i_gamma, 3)*evolt
            WRITE (bs_env%unit_nr, &
                   '(T2,A,T61,2F10.3)') 'Σˣ steep functions, q → 0 head, VBM, CBM at Γ (eV):', &
               sigma_parts(n_occ:n_occ + 1, i_gamma, 4)*evolt
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE add_sigma_x_of_steep_functions

! **************************************************************************************************
!> \brief Pairs (compensation Gaussian c of atom a, steep function h of atom a), ordered by c.
!> \param bs_env ...
!> \param gaussian_atom atom of each compensation Gaussian
!> \param hard_aos steep AO functions h of all atoms
!> \param ch_ao steep function h of the pair (c, h)
!> \param ch_comp compensation Gaussian c of the pair
!> \param ch_hard index of h in hard_aos
! **************************************************************************************************
   SUBROUTINE pairs_of_compensation_gaussians_and_steep_functions(bs_env, gaussian_atom, hard_aos, ch_ao, &
                                                                  ch_comp, ch_hard)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: gaussian_atom(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: hard_aos(:), ch_ao(:), ch_comp(:), &
                                                            ch_hard(:)

      INTEGER                                            :: c, i, i_ch, i_h, n_ch, n_h
      LOGICAL, ALLOCATABLE                               :: is_steep(:)

      ALLOCATE (is_steep(bs_env%n_ao), SOURCE=.TRUE.)
      is_steep(bs_env%valence_aos) = .FALSE.
      ALLOCATE (hard_aos(COUNT(is_steep)))
      hard_aos(:) = PACK([(i, i=1, bs_env%n_ao)], is_steep)
      n_h = SIZE(hard_aos)
      n_ch = 0
      DO c = 1, SIZE(gaussian_atom)
         n_ch = n_ch + COUNT(hard_aos >= bs_env%i_ao_start_from_atom(gaussian_atom(c)) .AND. &
                             hard_aos <= bs_env%i_ao_end_from_atom(gaussian_atom(c)))
      END DO
      ALLOCATE (ch_ao(n_ch), ch_comp(n_ch), ch_hard(n_ch))
      i_ch = 0
      DO c = 1, SIZE(gaussian_atom)
         DO i_h = 1, n_h
            IF (hard_aos(i_h) < bs_env%i_ao_start_from_atom(gaussian_atom(c)) .OR. &
                hard_aos(i_h) > bs_env%i_ao_end_from_atom(gaussian_atom(c))) CYCLE
            i_ch = i_ch + 1
            ch_ao(i_ch) = hard_aos(i_h)
            ch_hard(i_ch) = i_h
            ch_comp(i_ch) = c
         END DO
      END DO

   END SUBROUTINE pairs_of_compensation_gaussians_and_steep_functions

! **************************************************************************************************
!> \brief Rows of the bands that give the fit coefficients of the core parts of the pair densities,
!>        for χ of RI-RS RPA with core functions off the grid.
!>
!>        With the valence rows on the grid, ψ_p* ψ_q = ρᵛ_pq + Σ_a ρˢ_pq,a. In χ, ρˢ_pq,a is
!>        replaced by its Coulomb fit Σ_c d^c_pq g_c with the exact multipoles, c of the fit set of
!>        compensation_gaussians_of_atoms on a (p at k, q at k + q),
!>
!>           d^c_pq = Σ_h [C*_hp(k) B^c_hq(k+q) + B^c*_hp(k) C_hq(k+q)],
!>           B^c_hn(k) = Σ_(ν valence) T^c_hν(k) C_νn(k) + ½ Σ_(h' steep of a) T^c_hh' C_h'n(k),
!>
!>        h steep functions of atom a, T^c_hν(k) = Σ_R e^{ik·R} ∫ O_c(r) Y_lm ϕ_h ϕ_ν(· - R) with the
!>        radial fit operator O_c (compensation_fit_operator) in the one-centre expansion of
!>        one_centre_expansion_of_ao_functions. Each pair (c, h) gives two rows
!>        u = (C_h + B^c_h)/√2 and v = (C_h - B^c_h)/√2 with the signs +1 and -1,
!>        d^c_pq = Σ_h (u*_hp u_hq - v*_hp v_hq): a row enters χ like the value of ψ at a grid point.
!> \param bs_env ...
!> \param coeff C(k) of the SCF k of this rank, MOD(k-1,P), indexed (AO, band, local k, spin)
!> \param rows u and v, indexed (row, band, local k, spin)
!> \param row_gaussian compensation Gaussian c of each row
!> \param row_sign +1 for u, -1 for v
!> \param row_positions position of the atom of each row (folded into the cell)
! **************************************************************************************************
   SUBROUTINE compensation_rows_of_bands(bs_env, coeff, rows, row_gaussian, row_sign, row_positions)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: coeff(:, :, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: rows(:, :, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: row_gaussian(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: row_sign(:), row_positions(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compensation_rows_of_bands'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: b(:, :), f_k(:, :, :), g(:, :), &
                                                            hard_half(:, :), &
                                                            multipole_columns(:, :)
      INTEGER                                            :: first_c, handle, i, i_atom, i_k, ispin, &
                                                            j, n_ao, n_bands, n_c, n_ch, n_own
      INTEGER, ALLOCATABLE :: atom_ch(:), atom_gaussians(:), cells(:, :), ch_ao(:), ch_comp(:), &
         ch_hard(:), gaussian_atom(:), gaussian_lm(:), hard_aos(:), n_rad(:)
      LOGICAL, ALLOCATABLE                               :: is_hard(:)
      REAL(KIND=dp)                                      :: atom_position(3)
      REAL(KIND=dp), ALLOCATABLE :: compensation_operator(:, :, :), coulomb_kernel(:, :, :), &
         gaunt(:, :, :), gaussian_exponent(:), hard(:, :), radial_basis(:, :, :), radius(:), &
         valence_cells(:, :, :)

      CALL timeset(routineN, handle)

      n_ao = bs_env%n_ao
      n_bands = SIZE(coeff, 2)
      n_own = SIZE(coeff, 3)
      CALL compensation_gaussians_of_atoms(bs_env, fit_gaussian_set, gaussian_atom, gaussian_lm, gaussian_exponent)
      CALL pairs_of_compensation_gaussians_and_steep_functions(bs_env, gaussian_atom, hard_aos, ch_ao, ch_comp, &
                                                               ch_hard)
      n_ch = SIZE(ch_ao)
      ALLOCATE (rows(2*n_ch, n_bands, n_own, SIZE(coeff, 4)), row_gaussian(2*n_ch), row_sign(2*n_ch), &
                row_positions(3, 2*n_ch))
      row_gaussian(1:2*n_ch:2) = ch_comp
      row_gaussian(2:2*n_ch:2) = ch_comp
      row_sign(1:2*n_ch:2) = 1.0_dp
      row_sign(2:2*n_ch:2) = -1.0_dp
      ALLOCATE (is_hard(n_ao))
      DO i_atom = 1, bs_env%n_atom
         IF (.NOT. ANY(gaussian_atom == i_atom)) CYCLE
         atom_position(:) = pbc(bs_env%ri_rs%particle_set(i_atom)%r, bs_env%ri_rs%cell)
         is_hard(:) = .FALSE.
         is_hard(bs_env%i_ao_start_from_atom(i_atom):bs_env%i_ao_end_from_atom(i_atom)) = .TRUE.
         is_hard(bs_env%valence_aos) = .FALSE.
         CALL one_centre_expansion_of_ao_functions(bs_env, atom_position, is_hard, l_one_centre, &
                                                   n_radial_one_centre, radius, coulomb_kernel, gaunt, &
                                                   n_rad, radial_basis, cells, valence_cells, hard)
         n_c = SIZE(hard, 1)
         ALLOCATE (atom_gaussians, SOURCE=PACK([(i, i=1, SIZE(gaussian_atom))], gaussian_atom == i_atom))
         first_c = atom_gaussians(1)
         CALL compensation_operator_in_one_centre_functions( &
            l_one_centre, n_rad, radial_basis, gaunt, hard, PACK([(i, i=1, n_ao)], is_hard), &
            radial_operators_of_atom(radius, coulomb_kernel, gaussian_lm(atom_gaussians), &
                                     gaussian_exponent(atom_gaussians)), &
            gaussian_lm(atom_gaussians), compensation_operator)
         ALLOCATE (atom_ch(COUNT(is_hard(ch_ao))))
         atom_ch(:) = PACK([(i, i=1, n_ch)], is_hard(ch_ao))
         ALLOCATE (multipole_columns(n_c, SIZE(atom_ch)), hard_half(n_c, n_ao), g(n_c, n_bands), &
                   b(SIZE(atom_ch), n_bands))
         DO j = 1, SIZE(atom_ch)
            multipole_columns(:, j) = CMPLX(compensation_operator(:, ch_ao(atom_ch(j)), &
                                                                  ch_comp(atom_ch(j)) - first_c + 1), KIND=dp)
            row_positions(:, 2*atom_ch(j) - 1:2*atom_ch(j)) = SPREAD(atom_position, 2, 2)
         END DO
         hard_half(:, :) = CMPLX(0.5_dp*hard, KIND=dp)
         CALL bloch_sums_of_cells(bs_env%kpoints_scf_desymm%xkp(:, bs_env%para_env%mepos + 1: &
                                                                bs_env%nkp_scf_desymm:bs_env%para_env%num_pe), &
                                  cells, valence_cells, f_k)
         CPASSERT(SIZE(f_k, 3) == n_own)
         DO ispin = 1, SIZE(coeff, 4)
            DO i_k = 1, n_own
               ! g = F(k) C(k) + ½ H C(k), B = Tᵀ g
               CALL zgemm('N', 'N', n_c, n_bands, n_ao, z_one, f_k(:, :, i_k), n_c, coeff(:, :, i_k, ispin), &
                          n_ao, z_zero, g, n_c)
               CALL zgemm('N', 'N', n_c, n_bands, n_ao, z_one, hard_half, n_c, coeff(:, :, i_k, ispin), &
                          n_ao, z_one, g, n_c)
               CALL zgemm('T', 'N', SIZE(atom_ch), n_bands, n_c, z_one, multipole_columns, n_c, g, n_c, &
                          z_zero, b, SIZE(atom_ch))
               DO j = 1, SIZE(atom_ch)
                  rows(2*atom_ch(j) - 1, :, i_k, ispin) = (coeff(ch_ao(atom_ch(j)), :, i_k, ispin) + b(j, :))/SQRT(2.0_dp)
                  rows(2*atom_ch(j), :, i_k, ispin) = (coeff(ch_ao(atom_ch(j)), :, i_k, ispin) - b(j, :))/SQRT(2.0_dp)
               END DO
            END DO
         END DO
         DEALLOCATE (atom_ch, atom_gaussians, b, f_k, g, hard_half, multipole_columns)
      END DO

      CALL timestop(handle)

   END SUBROUTINE compensation_rows_of_bands

! **************************************************************************************************
!> \brief Coulomb matrix (g_c|v|g_c')(q) of the fit set of compensation Gaussians (χ of RPA) at the q
!>        of ri_rs_kp owned by this rank, in the convention of V_PQ(q) of
!>        compute_K_q_from_metric_and_coulomb (K = 0 left out at q = 0).
!> \param bs_env ...
!> \param coulomb (g_c|v|g_c')(q), indexed (c, c', local q of ri_rs_kp)
! **************************************************************************************************
   SUBROUTINE coulomb_of_compensation_gaussians(bs_env, coulomb)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: coulomb(:, :, :)

      INTEGER                                            :: c, cp, i_atom, i_q, i_z
      INTEGER, ALLOCATABLE                               :: fit_atom(:), fit_lm(:), smooth_atom(:), &
                                                            smooth_lm(:), smooth_of_fit(:)
      REAL(KIND=dp), ALLOCATABLE                         :: fit_exponent(:), smooth_exponent(:)
      REAL(KIND=dp) :: atom_positions(3, bs_env%n_atom)

      DO i_atom = 1, bs_env%n_atom
         atom_positions(:, i_atom) = pbc(bs_env%ri_rs%particle_set(i_atom)%r, bs_env%ri_rs%cell)
      END DO
      CALL compensation_gaussians_of_atoms(bs_env, smooth_gaussian_set, smooth_atom, smooth_lm, smooth_exponent)
      CALL compensation_gaussians_of_atoms(bs_env, fit_gaussian_set, fit_atom, fit_lm, fit_exponent)
      ALLOCATE (smooth_of_fit, SOURCE=smooth_gaussian_of_each_gaussian(smooth_atom, smooth_lm, fit_atom, fit_lm))
      ALLOCATE (coulomb(SIZE(fit_atom), SIZE(fit_atom), SIZE(bs_env%ri_rs_kp%Z_lP_q, 3)), SOURCE=z_zero)
      DO i_q = 1, bs_env%ri_rs_kp%nkp
         i_z = bs_env%ri_rs_kp%local_index_of_q(i_q)
         IF (i_z == 0 .OR. MODULO(i_q, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE
         CALL coulomb_of_compensation_gaussians_at_q(bs_env, atom_positions, bs_env%ri_rs_kp%qpoints%xkp(:, i_q), &
                                                     fit_atom, fit_lm, fit_exponent, smooth_atom, smooth_lm, &
                                                     smooth_exponent, coulomb(:, :, i_z))
         ! q = 0: the K = 0 term of the one-centre part, 4π/(Ω K²) f_c(K) f_c'(K)* at K → 0 for l = 0
         IF (ANY(ABS(bs_env%ri_rs_kp%qpoints%xkp(:, i_q)) > 1.0E-10_dp)) CYCLE
         DO cp = 1, SIZE(fit_atom)
            DO c = 1, SIZE(fit_atom)
               IF (fit_lm(c) /= 1 .OR. fit_lm(cp) /= 1) CYCLE
               coulomb(c, cp, i_z) = coulomb(c, cp, i_z) - 4.0_dp*pi*fourpi/bs_env%ri_rs%cell%deth* &
                                     (0.25_dp/smooth_exponent(smooth_of_fit(c)) - 0.25_dp/fit_exponent(c) + &
                                      0.25_dp/smooth_exponent(smooth_of_fit(cp)) - 0.25_dp/fit_exponent(cp))
            END DO
         END DO
      END DO

   END SUBROUTINE coulomb_of_compensation_gaussians

! **************************************************************************************************
!> \brief Coulomb matrix of periodic compensation Gaussians g_c at q. g_c - s(c), with the smooth
!>        Gaussian s(c) of the same (a, l, m), has no multipole and does not reach the other atoms,
!>
!>           (g_c|g_c')(q) = (s(c)|s(c'))(q) + δ_s(c)s(c') [(g_c|g_c') - (s(c)|s(c))]_one centre;
!>
!>        at q = 0 the K = 0 term is left out of (s(c)|s(c')) but not of the one-centre part.
!> \param bs_env ...
!> \param atom_positions ...
!> \param q_frac q in units of the reciprocal lattice vectors
!> \param gaussian_atom ...
!> \param gaussian_lm ...
!> \param gaussian_exponent ...
!> \param smooth_atom atom of each smooth Gaussian
!> \param smooth_lm ...
!> \param smooth_exponent ...
!> \param coulomb (g_c|g_c')(q)
! **************************************************************************************************
   SUBROUTINE coulomb_of_compensation_gaussians_at_q(bs_env, atom_positions, q_frac, gaussian_atom, gaussian_lm, &
                                                     gaussian_exponent, smooth_atom, smooth_lm, smooth_exponent, &
                                                     coulomb)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :), q_frac(3)
      INTEGER, INTENT(IN)                                :: gaussian_atom(:), gaussian_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: gaussian_exponent(:)
      INTEGER, INTENT(IN)                                :: smooth_atom(:), smooth_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: smooth_exponent(:)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: coulomb(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: smooth_coulomb(:, :)
      INTEGER                                            :: c, cp, l
      INTEGER, ALLOCATABLE                               :: smooth_of(:)

      ALLOCATE (smooth_of, SOURCE=smooth_gaussian_of_each_gaussian(smooth_atom, smooth_lm, gaussian_atom, gaussian_lm))
      ALLOCATE (smooth_coulomb(SIZE(smooth_atom), SIZE(smooth_atom)))
      CALL compensation_coulomb_matrix(bs_env, atom_positions, q_frac, smooth_atom, smooth_lm, smooth_exponent, &
                                       smooth_coulomb)
      coulomb(:, :) = smooth_coulomb(smooth_of, smooth_of)
      DO cp = 1, SIZE(gaussian_atom)
         DO c = 1, SIZE(gaussian_atom)
            IF (smooth_of(c) == smooth_of(cp)) THEN
               l = INT(SQRT(REAL(gaussian_lm(c) - 1, dp)))
               coulomb(c, cp) = coulomb(c, cp) + &
                                coulomb_of_gaussians_on_one_centre(l, gaussian_exponent(c), gaussian_exponent(cp)) - &
                                coulomb_of_gaussians_on_one_centre(l, smooth_exponent(smooth_of(c)), &
                                                                   smooth_exponent(smooth_of(c)))
            END IF
         END DO
      END DO

   END SUBROUTINE coulomb_of_compensation_gaussians_at_q

! **************************************************************************************************
!> \brief Smooth compensation Gaussian with the atom and lm of each Gaussian of another set.
!> \param smooth_atom ...
!> \param smooth_lm ...
!> \param gaussian_atom ...
!> \param gaussian_lm ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION smooth_gaussian_of_each_gaussian(smooth_atom, smooth_lm, gaussian_atom, gaussian_lm) RESULT(smooth_of)
      INTEGER, INTENT(IN)                                :: smooth_atom(:), smooth_lm(:), &
                                                            gaussian_atom(:), gaussian_lm(:)
      INTEGER                                            :: smooth_of(SIZE(gaussian_atom))

      INTEGER                                            :: c

      DO c = 1, SIZE(gaussian_atom)
         smooth_of(c) = FINDLOC(smooth_atom == gaussian_atom(c) .AND. smooth_lm == gaussian_lm(c), .TRUE., 1)
      END DO

   END FUNCTION smooth_gaussian_of_each_gaussian

! **************************************************************************************************
!> \brief One-centre terms Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a] of add_sigma_x_of_steep_functions and the
!>        multipoles
!>        of the pair densities with a steep function.
!>
!>        All AO functions are expanded around atom a, ϕ_μ(r) = Σ_lm f_μ,lm(r) Y_lm(r̂) (l <=
!>        l_one_centre,
!>        radial functions in an orthonormal basis on a logarithmic grid). The one-centre
!>        coefficients
!>        of the bands are G(k) = [F(k) C(k); H C(k)], F(k) = Σ_R e^{ik·R} F_R of the valence
!>        functions,
!>        H of the steep functions of atom a. The exchange X is built once from the local density
!>        matrix
!>        D = 1/N_k Σ_k' Re G_occ(k') G_occ(k')† and Σ_n(k) = Re [G(k)† X G(k)]_nn. All sums over k
!>        are
!>        matrix products over batches of k.
!> \param bs_env ...
!> \param atom_positions ...
!> \param own_coeff C(k) of the k of this rank
!> \param coeff_occ C_occ(k') of the k' of the mesh
!> \param exchange_atom atom of each compensation Gaussian c of ĝ
!> \param exchange_lm lm of each c
!> \param exchange_exponent exponent of each c
!> \param ch_ao steep function h of the pair (c, h)
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param sigma_one_centre Σ_n(k), k of this rank
!> \param multipole_occ Σ_(λ valence) Q^c_hλ C_λm(k'), k' of this rank
!> \param multipole_own Σ_λ Q^c_hλ C_λn(k), all λ, k of this rank
! **************************************************************************************************
   SUBROUTINE one_centre_exchange_and_multipoles(bs_env, atom_positions, own_coeff, coeff_occ, &
                                                 exchange_atom, exchange_lm, exchange_exponent, ch_ao, ch_comp, &
                                                 sigma_one_centre, multipole_occ, multipole_own)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: own_coeff(:, :, :), coeff_occ(:, :, :)
      INTEGER, INTENT(IN)                                :: exchange_atom(:), exchange_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: exchange_exponent(:)
      INTEGER, INTENT(IN)                                :: ch_ao(:), ch_comp(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_one_centre(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: multipole_occ(:, :, :), &
                                                            multipole_own(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'one_centre_exchange_and_multipoles'
      REAL(KIND=dp), PARAMETER                           :: elements_per_batch = 1.0E7_dp

      COMPLEX(KIND=dp), ALLOCATABLE                      :: f_k(:, :, :), g(:, :), &
                                                            hard_complex(:, :), &
                                                            multipole_atom(:, :), &
                                                            multipole_columns(:, :)
      INTEGER :: cols_per_thread, first_col, first_k, handle, i, i_atom, i_k, i_kp, i_local, j, &
         n_ao, n_c, n_ch_atom, n_cols, n_k, n_k_batch, n_kp_scf, n_occ, n_own, n_threads, t, tp
      INTEGER, ALLOCATABLE                               :: atom_ch(:), atom_gaussians(:), &
                                                            cells(:, :), n_rad(:), own_kpoints(:), &
                                                            scf_kpoints(:)
      LOGICAL, ALLOCATABLE                               :: is_hard(:)
      REAL(KIND=dp), ALLOCATABLE :: coulomb_kernel(:, :, :), density_matrix(:, :, :, :), &
         density_matrix_stacked(:, :), exchange(:, :, :, :), exchange_stacked(:, :), &
         g_split(:, :), gaunt(:, :, :), hard(:, :), multipole_operator(:, :, :), &
         radial_basis(:, :, :), radius(:), valence_cells(:, :, :), y(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_ao = bs_env%n_ao
      n_occ = SIZE(coeff_occ, 2)
      n_kp_scf = SIZE(coeff_occ, 3)
      n_own = SIZE(own_coeff, 3)
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      ! k' of the SCF mesh and k of the band k-points of this rank
      ALLOCATE (scf_kpoints((n_kp_scf - env%mepos + env%num_pe - 1)/env%num_pe), own_kpoints(n_own))
      scf_kpoints(:) = [(i_kp, i_kp=env%mepos + 1, n_kp_scf, env%num_pe)]
      own_kpoints(:) = [(env%mepos + 1 + (i_local - 1)*env%num_pe, i_local=1, n_own)]
      ALLOCATE (is_hard(n_ao))
      DO i_atom = 1, bs_env%n_atom
         is_hard(:) = .FALSE.
         is_hard(bs_env%i_ao_start_from_atom(i_atom):bs_env%i_ao_end_from_atom(i_atom)) = .TRUE.
         is_hard(bs_env%valence_aos) = .FALSE.
         IF (.NOT. ANY(is_hard)) CYCLE
         CALL one_centre_expansion_of_ao_functions(bs_env, atom_positions(:, i_atom), is_hard, &
                                                   l_one_centre, n_radial_one_centre, &
                                                   radius, coulomb_kernel, gaunt, n_rad, &
                                                   radial_basis, cells, &
                                                   valence_cells, hard)
         n_c = SIZE(hard, 1)
         ALLOCATE (atom_gaussians, SOURCE=PACK([(i, i=1, SIZE(exchange_atom))], exchange_atom == i_atom))
         CALL compensation_operator_in_one_centre_functions( &
            l_one_centre, n_rad, radial_basis, gaunt, hard, PACK([(i, i=1, n_ao)], is_hard), &
            radial_operators_of_atom(radius, coulomb_kernel, exchange_lm(atom_gaussians), &
                                     exchange_exponent(atom_gaussians)), &
            exchange_lm(atom_gaussians), multipole_operator)
         ! Q^c_hx of the pairs (c, h) of this atom as columns
         ALLOCATE (atom_ch(COUNT(is_hard(ch_ao))))
         atom_ch(:) = PACK([(i, i=1, SIZE(ch_ao))], is_hard(ch_ao))
         n_ch_atom = SIZE(atom_ch)
         ALLOCATE (multipole_columns(n_c, n_ch_atom), multipole_atom(n_ch_atom, n_ao), &
                   hard_complex(n_c, n_ao))
         DO j = 1, n_ch_atom
            multipole_columns(:, j) = CMPLX(multipole_operator(:, ch_ao(atom_ch(j)), &
                                                               ch_comp(atom_ch(j)) - atom_gaussians(1) + 1), KIND=dp)
         END DO
         hard_complex(:, :) = CMPLX(hard, KIND=dp)
         n_k_batch = MAX(1, INT(elements_per_batch/REAL(n_c*n_ao, dp)))

         ! D = 1/N_k Σ_k' Re G_occ(k') G_occ(k')†; the k' of a batch on the OpenMP threads, then the
         ! product of the batch with blocks of columns of D on the threads
         ALLOCATE (density_matrix_stacked(2*n_c, 2*n_c), g(2*n_c, n_ao))
         density_matrix_stacked = 0.0_dp
         cols_per_thread = (2*n_c + n_threads - 1)/n_threads
         DO first_k = 1, SIZE(scf_kpoints), n_k_batch
            n_k = MIN(n_k_batch, SIZE(scf_kpoints) - first_k + 1)
            CALL bloch_sums_of_cells( &
               bs_env%kpoints_DOS%xkp(:, scf_kpoints(first_k:first_k + n_k - 1)), cells, &
               valence_cells, f_k)
            ALLOCATE (g_split(2*n_c, 2*n_occ*n_k))
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(atom_ch, coeff_occ, f_k, first_k, g_split, hard_complex) &
            !$OMP SHARED(multipole_columns, scf_kpoints) &
            !$OMP SHARED(multipole_occ, n_ao, n_c, n_ch_atom, n_k, n_occ) &
            !$OMP PRIVATE(g, i_kp, multipole_atom)
            DO i_k = 1, n_k
               i_kp = scf_kpoints(first_k + i_k - 1)
               CALL zgemm('N', 'N', n_c, n_occ, n_ao, z_one, f_k(:, :, i_k), n_c, &
                          coeff_occ(:, :, i_kp), n_ao, z_zero, g, 2*n_c)
               CALL zgemm('N', 'N', n_c, n_occ, n_ao, z_one, hard_complex, n_c, &
                          coeff_occ(:, :, i_kp), n_ao, z_zero, g(n_c + 1, 1), 2*n_c)
               g_split(:, 2*n_occ*(i_k - 1) + 1:2*n_occ*(i_k - 1) + n_occ) = REAL(g(:, 1:n_occ), &
                                                                                  KIND=dp)
               g_split(:, 2*n_occ*(i_k - 1) + n_occ + 1:2*n_occ*i_k) = AIMAG(g(:, 1:n_occ))
               ! Σ_(λ valence) Q^c_hλ(k') C_λm(k')
               CALL zgemm('T', 'N', n_ch_atom, n_occ, n_c, z_one, multipole_columns, n_c, g, &
                          2*n_c, z_zero, &
                          multipole_atom, n_ch_atom)
               multipole_occ(atom_ch, :, i_kp) = multipole_atom(:, 1:n_occ)
            END DO
            !$OMP END PARALLEL DO
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
            !$OMP SHARED(cols_per_thread, density_matrix_stacked, g_split, n_c, n_k, n_kp_scf) &
            !$OMP SHARED(n_occ) &
            !$OMP PRIVATE(n_cols)
            DO first_col = 1, 2*n_c, cols_per_thread
               n_cols = MIN(cols_per_thread, 2*n_c - first_col + 1)
               CALL dgemm('N', 'T', 2*n_c, n_cols, 2*n_occ*n_k, 1.0_dp/REAL(n_kp_scf, dp), &
                          g_split, 2*n_c, g_split(first_col:, 1), 2*n_c, 1.0_dp, &
                          density_matrix_stacked(:, first_col), 2*n_c)
            END DO
            !$OMP END PARALLEL DO
            DEALLOCATE (f_k, g_split)
         END DO
         CALL env%sum(density_matrix_stacked)
         ALLOCATE (density_matrix(n_c, n_c, 2, 2))
         DO tp = 1, 2
            DO t = 1, 2
               density_matrix(:, :, t, tp) = density_matrix_stacked((t - 1)*n_c + 1:t*n_c, &
                                                                    (tp - 1)*n_c + 1:tp*n_c)
            END DO
         END DO
         CALL exchange_in_one_centre_functions(env, l_one_centre, n_rad, radial_basis, radius, &
                                               coulomb_kernel, gaunt, &
                                               INT(SQRT(REAL(MAXVAL(exchange_lm(atom_gaussians)) - 1, dp))), &
                                               exchange_exponent(atom_gaussians(1)), &
                                               ANY(hard /= 0.0_dp, DIM=2), density_matrix, exchange)
         ALLOCATE (exchange_stacked(2*n_c, 2*n_c))
         DO tp = 1, 2
            DO t = 1, 2
               exchange_stacked((t - 1)*n_c + 1:t*n_c, (tp - 1)*n_c + 1:tp*n_c) = exchange(:, :, &
                                                                                           t, tp)
            END DO
         END DO

         ! Σ_n(k) = Re [G(k)† X G(k)]_nn, with real and imaginary part of G as columns of one real
         ! matrix;
         ! the k of a batch on the OpenMP threads
         ALLOCATE (g_split(2*n_c, 2*n_ao), y(2*n_c, 2*n_ao))
         DO first_k = 1, n_own, n_k_batch
            n_k = MIN(n_k_batch, n_own - first_k + 1)
            CALL bloch_sums_of_cells( &
               bs_env%kpoints_DOS%xkp(:, own_kpoints(first_k:first_k + n_k - 1)), cells, &
               valence_cells, f_k)
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(atom_ch, exchange_stacked, f_k, first_k, hard_complex) &
            !$OMP SHARED(multipole_columns, own_kpoints) &
            !$OMP SHARED(multipole_own, n_ao, n_c, n_ch_atom, n_k, own_coeff, sigma_one_centre) &
            !$OMP PRIVATE(g, g_split, i_kp, i_local, multipole_atom, y)
            DO i_k = 1, n_k
               i_local = first_k + i_k - 1
               i_kp = own_kpoints(i_local)
               CALL zgemm('N', 'N', n_c, n_ao, n_ao, z_one, f_k(:, :, i_k), n_c, &
                          own_coeff(:, :, i_local), n_ao, z_zero, g, 2*n_c)
               CALL zgemm('N', 'N', n_c, n_ao, n_ao, z_one, hard_complex, n_c, &
                          own_coeff(:, :, i_local), n_ao, z_zero, g(n_c + 1, 1), 2*n_c)
               g_split(:, 1:n_ao) = REAL(g, KIND=dp)
               g_split(:, n_ao + 1:) = AIMAG(g)
               CALL dgemm('N', 'N', 2*n_c, 2*n_ao, 2*n_c, 1.0_dp, exchange_stacked, 2*n_c, &
                          g_split, 2*n_c, 0.0_dp, &
                          y, 2*n_c)
               sigma_one_centre(:, i_kp) = sigma_one_centre(:, i_kp) &
                                           + SUM(g_split(:, 1:n_ao)*y(:, 1:n_ao) &
                                                 + g_split(:, n_ao + 1:)*y(:, n_ao + 1:), DIM=1)
               ! Σ_λ Q^c_hλ C_λn(k) of the valence and the steep functions λ
               g(1:n_c, :) = g(1:n_c, :) + g(n_c + 1:, :)
               CALL zgemm('T', 'N', n_ch_atom, n_ao, n_c, z_one, multipole_columns, n_c, g, 2*n_c, &
                          z_zero, &
                          multipole_atom, n_ch_atom)
               multipole_own(atom_ch, :, i_local) = multipole_atom
            END DO
            !$OMP END PARALLEL DO
            DEALLOCATE (f_k)
         END DO
         DEALLOCATE (atom_ch, atom_gaussians, density_matrix, density_matrix_stacked, exchange, exchange_stacked, &
                     g, g_split, hard_complex, multipole_atom, multipole_columns, &
                     multipole_operator, y)
      END DO

      CALL timestop(handle)

   END SUBROUTINE one_centre_exchange_and_multipoles

! **************************************************************************************************
!> \brief (ĝ|ĝ) of add_sigma_x_of_steep_functions and the q → 0 head of the whole pair densities.
!>
!>        The charge of compensation Gaussian c in the pair density ψ*_mk' ψ_nk is
!>        Z_c(m, n) = Σ_(α of c) A_αm(k')* B_αn(k), with two kinds of α = (c, h):
!>
!>           A = C_hm(k'),               B = [Q^c C(k)]_hn     (all functions at k),
!>           A = [Q^c C_occ(k')]_hm,     B = C_hn(k)           (valence functions at k').
!>
!>        Then -1/N_k Σ_k'm Σ_cc' Z_c* W_cc'(k - k') Z_c' = -1/N_k Σ_αα' B_αn* T_αα'(k) B_α'n with
!>        T_αα'(k) = Σ_k' W_c(α)c(α')(k - k') P_αα'(k') and P(k') = A(k') A(k')†. P is stored for
!>        the
!>        n_h + n_ch different rows of A (the first kind does not depend on c).
!> \param bs_env ...
!> \param atom_positions ...
!> \param madelung Madelung constant of the Born-von Kármán supercell
!> \param exchange_atom atom of each compensation Gaussian c of ĝ
!> \param exchange_lm lm of each c
!> \param exchange_exponent exponent of each c
!> \param smooth_atom atom of each smooth compensation Gaussian
!> \param smooth_lm ...
!> \param smooth_exponent ...
!> \param own_coeff C(k) of the k of this rank
!> \param coeff_occ C_occ(k') of the k' of the mesh
!> \param multipole_occ Σ_(λ valence) Q^c_hλ C_λm(k') of all k'
!> \param multipole_own Σ_λ Q^c_hλ C_λn(k) of the k of this rank
!> \param hard_aos steep AO functions
!> \param ch_ao steep function h of the pair (c, h)
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param ch_hard index of h in hard_aos
!> \param coulomb_mesh (ĝ_a|ĝ_b) at q = R/N of the mesh, indexed by the class of R
!> \param sigma_compensation (ĝ|ĝ) part of Σ_n(k), k of this rank
!> \param sigma_head q → 0 head and K = 0 term of 2 Re (ρᵛ|ĝ - ŝ) at q = 0 of Σ_n(k), occupied bands, k of this rank
! **************************************************************************************************
   SUBROUTINE compensation_compensation_exchange(bs_env, atom_positions, madelung, exchange_atom, &
                                                 exchange_lm, exchange_exponent, smooth_atom, &
                                                 smooth_lm, smooth_exponent, own_coeff, coeff_occ, &
                                                 multipole_occ, multipole_own, hard_aos, ch_ao, &
                                                 ch_comp, ch_hard, &
                                                 coulomb_mesh, sigma_compensation, sigma_head)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :), madelung
      INTEGER, INTENT(IN)                                :: exchange_atom(:), exchange_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: exchange_exponent(:)
      INTEGER, INTENT(IN)                                :: smooth_atom(:), smooth_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: smooth_exponent(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: own_coeff(:, :, :), coeff_occ(:, :, :), &
                                                            multipole_occ(:, :, :), &
                                                            multipole_own(:, :, :)
      INTEGER, INTENT(IN)                                :: hard_aos(:), ch_ao(:), ch_comp(:), &
                                                            ch_hard(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: coulomb_mesh(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_compensation(:, :), &
                                                            sigma_head(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compensation_compensation_exchange'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: a_rows(:, :), b(:, :), coulomb(:, :), &
                                                            p(:, :, :), t(:, :), tb(:, :)
      INTEGER                                            :: alpha, alpha_p, c, handle, i, i_kp, &
                                                            i_local, j_kp, j_self, n_alpha, n_ao, &
                                                            n_ch, n_h, n_kp_scf, n_occ, n_own, &
                                                            n_rows
      INTEGER, ALLOCATABLE                               :: comp_of_alpha(:), row_of_alpha(:), &
                                                            smooth_of(:)
      REAL(KIND=dp)                                      :: q_frac(3), q_mesh(3)
      REAL(KIND=dp), ALLOCATABLE                         :: kappa(:)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_ao = bs_env%n_ao
      n_occ = SIZE(coeff_occ, 2)
      n_kp_scf = SIZE(coeff_occ, 3)
      n_own = SIZE(own_coeff, 3)
      n_h = SIZE(hard_aos)
      n_ch = SIZE(ch_ao)
      n_rows = n_h + n_ch
      n_alpha = 2*n_ch
      ALLOCATE (row_of_alpha(n_alpha), comp_of_alpha(n_alpha))
      row_of_alpha(:) = [ch_hard, n_h + [(i, i=1, n_ch)]]
      comp_of_alpha(:) = [ch_comp, ch_comp]
      ! κ_c = 4π √(4π)/Ω (1/4η - 1/4β) of the l = 0 Gaussians c: K → 0 limit of 4π/(Ω K²) (f_c - f_s(c))(K)
      ALLOCATE (smooth_of, SOURCE=smooth_gaussian_of_each_gaussian(smooth_atom, smooth_lm, exchange_atom, exchange_lm))
      ALLOCATE (kappa(SIZE(exchange_atom)), SOURCE=0.0_dp)
      WHERE (exchange_lm == 1) kappa = fourpi*SQRT(fourpi)/bs_env%ri_rs%cell%deth* &
                                       (0.25_dp/smooth_exponent(smooth_of) - 0.25_dp/exchange_exponent)

      ! P(k') = A(k') A(k')†
      ALLOCATE (a_rows(n_rows, n_occ), p(n_rows, n_rows, n_kp_scf))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(coeff_occ, hard_aos, multipole_occ, n_h, n_kp_scf, n_occ, n_rows, p) &
      !$OMP PRIVATE(a_rows)
      DO j_kp = 1, n_kp_scf
         a_rows(1:n_h, :) = coeff_occ(hard_aos, :, j_kp)
         a_rows(n_h + 1:, :) = multipole_occ(:, :, j_kp)
         CALL zgemm('N', 'C', n_rows, n_rows, n_occ, z_one, a_rows, n_rows, a_rows, n_rows, &
                    z_zero, p(:, :, j_kp), n_rows)
      END DO
      !$OMP END PARALLEL DO

      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
      !$OMP SHARED(atom_positions, bs_env, ch_ao, comp_of_alpha, coulomb_mesh, env) &
      !$OMP SHARED(coeff_occ, exchange_atom, exchange_exponent, exchange_lm, hard_aos, kappa) &
      !$OMP SHARED(madelung, multipole_occ, smooth_atom, smooth_exponent, smooth_lm) &
      !$OMP SHARED(multipole_own, n_alpha, n_ao, n_ch, n_h, n_kp_scf, n_occ, n_own, own_coeff, p) &
      !$OMP SHARED(row_of_alpha, sigma_compensation, sigma_head) &
      !$OMP PRIVATE(alpha, alpha_p, b, c, coulomb, i_kp, j_kp, j_self, q_frac, q_mesh, t, tb)
      DO i_local = 1, n_own
         i_kp = env%mepos + 1 + (i_local - 1)*env%num_pe
         ALLOCATE (t(n_alpha, n_alpha), b(n_alpha, n_ao), tb(n_alpha, n_ao), &
                   coulomb(SIZE(coulomb_mesh, 1), SIZE(coulomb_mesh, 1)))
         t = z_zero
         j_self = 0
         DO j_kp = 1, n_kp_scf
            q_frac(:) = bs_env%kpoints_DOS%xkp(:, i_kp) - bs_env%kpoints_DOS%xkp(:, j_kp)
            ! k - k' of the mesh: from the table; other k (band path): reciprocal-space sum
            q_mesh(:) = q_frac*REAL(bs_env%kpoints_scf_desymm%nkp_grid, dp)
            IF (ALL(ABS(q_mesh - ANINT(q_mesh)) < 1.0E-6_dp)) THEN
               coulomb(:, :) = coulomb_mesh(:, :, class_of_cell(NINT(q_mesh), &
                                                                bs_env%kpoints_scf_desymm%nkp_grid))
            ELSE
               CALL coulomb_of_compensation_gaussians_at_q(bs_env, atom_positions, q_frac, exchange_atom, &
                                                           exchange_lm, exchange_exponent, smooth_atom, &
                                                           smooth_lm, smooth_exponent, coulomb)
            END IF
            DO alpha_p = 1, n_alpha
               DO alpha = 1, n_alpha
                  t(alpha, alpha_p) = t(alpha, alpha_p) + coulomb(comp_of_alpha(alpha), &
                                                                  comp_of_alpha(alpha_p))* &
                                      p(row_of_alpha(alpha), row_of_alpha(alpha_p), j_kp)
               END DO
            END DO
            ! q → 0 head of the Coulomb interaction of the whole pair densities (charge δ_mn at q =
            ! 0)
            IF (ALL(ABS(q_frac - ANINT(q_frac)) < 1.0E-8_dp)) THEN
               sigma_head(1:n_occ, i_kp) = sigma_head(1:n_occ, i_kp) - madelung
               j_self = j_kp
            END IF
         END DO
         b(1:n_ch, :) = multipole_own(:, :, i_local)
         b(n_ch + 1:, :) = own_coeff(ch_ao, :, i_local)
         ! q = 0: K = 0 term of 2 Re (ρᵛ|ĝ - ŝ), -2 Re Σ_c κ_c Z_c(m, n) ∫ρᵛ_mn* with
         ! ∫ρᵛ_mn = δ_mn - √(4π) Σ_c Z_c(m, n); its Z* Z part cancels the K = 0 term of the one-centre
         ! part of (ĝ|ĝ), both are left out
         IF (j_self > 0) THEN
            DO alpha = 1, n_alpha
               c = comp_of_alpha(alpha)
               IF (alpha <= n_ch) THEN
                  sigma_head(1:n_occ, i_kp) = sigma_head(1:n_occ, i_kp) + 2.0_dp*kappa(c)/REAL(n_kp_scf, dp)* &
                                              REAL(CONJG(coeff_occ(hard_aos(row_of_alpha(alpha)), :, j_self))* &
                                                   b(alpha, 1:n_occ), KIND=dp)
               ELSE
                  sigma_head(1:n_occ, i_kp) = sigma_head(1:n_occ, i_kp) + 2.0_dp*kappa(c)/REAL(n_kp_scf, dp)* &
                                              REAL(CONJG(multipole_occ(row_of_alpha(alpha) - n_h, :, j_self))* &
                                                   b(alpha, 1:n_occ), KIND=dp)
               END IF
            END DO
         END IF
         CALL zgemm('N', 'N', n_alpha, n_ao, n_alpha, z_one, t, n_alpha, b, n_alpha, z_zero, tb, &
                    n_alpha)
         sigma_compensation(:, i_kp) = sigma_compensation(:, i_kp) - &
                                       REAL(SUM(CONJG(b)*tb, DIM=1), KIND=dp)/REAL(n_kp_scf, dp)
         DEALLOCATE (t, b, tb, coulomb)
      END DO
      !$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE compensation_compensation_exchange

! **************************************************************************************************
!> \brief 2 Re (ρᵛ|ĝ) of add_sigma_x_of_steep_functions,
!>
!>           -2 Re Σ_l ψᵛ_n(k, r_l)* Σ_R e^{ik·R} Σ_c W_lc(R) [t1_lh(R) (Q^c C(k))_hn + t2_l,ch(R)
!>           C_hn(k)],
!>
!>        t1_lh(k') = Σ_m ψᵛ_m(k', r_l) C_hm(k')*, t2_l,ch(k') = Σ_m ψᵛ_m(k', r_l) [Q^c
!>        C_occ(k')]_hm*,
!>        t(R) = 1/N_k Σ_k' e^{-ik'·R} t(k'), W_lc(R) = 1/N_q Σ_q e^{-iq·R} W_lc(q), W_lc(q) the
!>        potential of g_c at the point l times its quadrature weight (one q: the same for all q,
!>        W_lc(R) only for R = 0). Each MPI rank has a block of points; with
!>        ψᵛ_n(k, r_l) = Σ_μ ϕ_μ(k, r_l) C_μn(k) the sum over l becomes z_μ(k) = Σ_l ϕ_μ(k, r_l)*
!>        s_l(k)
!>        for all k, which is summed over the ranks onto the rank that owns k (reduce-scatter) and
!>        contracted
!>        with C(k) there.
!>        BLAS runs on one thread: the products are split into blocks of columns on the OpenMP
!>        threads.
!> \param bs_env ...
!> \param points the points l of this rank
!> \param potential_of_compensation W_lc(q) of the points l of this rank, all q of the mesh or one q
!> \param own_coeff C(k) of the k of this rank
!> \param coeff_occ C_occ(k') of the k' of the mesh
!> \param multipole_occ Σ_(λ valence) Q^c_hλ C_λm(k') of all k'
!> \param multipole_own Σ_λ Q^c_hλ C_λn(k) of the k of this rank
!> \param hard_aos steep AO functions
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param ch_hard index of h in hard_aos
!> \param sigma_valence_compensation 2 Re (ρᵛ|ĝ) part of Σ_n(k), k of this rank
! **************************************************************************************************
   SUBROUTINE valence_compensation_exchange(bs_env, points, potential_of_compensation, own_coeff, coeff_occ, &
                                            multipole_occ, multipole_own, hard_aos, ch_comp, ch_hard, &
                                            sigma_valence_compensation)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: points(:, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN) :: potential_of_compensation(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: own_coeff(:, :, :), coeff_occ(:, :, :), &
                                                            multipole_occ(:, :, :), &
                                                            multipole_own(:, :, :)
      INTEGER, INTENT(IN)                                :: hard_aos(:), ch_comp(:), ch_hard(:)
      REAL(KIND=dp), INTENT(INOUT) :: sigma_valence_compensation(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'valence_compensation_exchange'
      REAL(KIND=dp), PARAMETER                           :: elements_per_batch = 1.0E7_dp

      COMPLEX(KIND=dp), ALLOCATABLE :: b(:, :), bloch_phase(:, :), coeff_hard_occ(:, :, :), &
         phase_back(:, :), phase_forward(:, :), phi_k(:, :, :), potential_R(:, :, :), psi(:, :), &
         s(:, :, :), t(:, :, :), t_R(:, :, :), u(:, :, :), y(:, :), z_own(:), z_send(:, :)
      INTEGER :: c, cells_per_thread, first_block, first_l, handle, i_cell, i_ch, i_kp, i_local, &
         i_R, j_kp, k_per_thread, last_l, n, n_ao, n_batch, n_block, n_cells_3c, n_cells_bvk, &
         n_ch, n_comp, n_h, n_kp, n_kp_scf, n_occ, n_own, n_own_max, n_own_points, n_steep, &
         n_threads
      INTEGER, ALLOCATABLE                               :: bvk_cells(:, :)
      REAL(KIND=dp)                                      :: points_centre(3), points_radius
      REAL(KIND=dp), ALLOCATABLE                         :: phi_cells(:, :, :), phi_R(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_ao = bs_env%n_ao
      n_occ = SIZE(coeff_occ, 2)
      n_kp_scf = SIZE(coeff_occ, 3)
      n_kp = bs_env%kpoints_DOS%nkp
      n_own = SIZE(own_coeff, 3)
      n_own_points = SIZE(potential_of_compensation, 1)
      n_comp = SIZE(potential_of_compensation, 2)
      n_h = SIZE(hard_aos)
      n_ch = SIZE(ch_comp)
      n_steep = n_h + n_ch
      n_cells_3c = bs_env%nimages_3c

      ! cells of the Born-von Kármán supercell, centred at the origin (only R = 0 for a potential
      ! that is the same for all q); Fourier phases between them and k
      n_cells_bvk = PRODUCT(bs_env%kpoints_scf_desymm%nkp_grid)
      IF (SIZE(potential_of_compensation, 3) == 1) n_cells_bvk = 1
      ALLOCATE (bvk_cells(3, n_cells_bvk))
      DO i_cell = 1, n_cells_bvk
         bvk_cells(:, i_cell) = cell_of_class(i_cell, bs_env%kpoints_scf_desymm%nkp_grid)
      END DO
      ALLOCATE (bloch_phase(n_kp_scf, n_cells_bvk), phase_forward(n_kp_scf, n_cells_bvk), &
                phase_back(n_cells_bvk, n_kp))
      DO i_cell = 1, n_cells_bvk
         DO j_kp = 1, n_kp_scf
            bloch_phase(j_kp, i_cell) = EXP(-gaussi*twopi*SUM(bs_env%kpoints_chi_eps_W%xkp(:, &
                                                                                           j_kp)* &
                                                              REAL(bvk_cells(:, i_cell), &
                                                                   dp)))/REAL(n_kp_scf, dp)
            phase_forward(j_kp, i_cell) = EXP(-gaussi*twopi*SUM(bs_env%kpoints_DOS%xkp(:, j_kp)* &
                                                                REAL(bvk_cells(:, i_cell), &
                                                                     dp)))/REAL(n_kp_scf, dp)
         END DO
         DO i_kp = 1, n_kp
            phase_back(i_cell, i_kp) &
               = EXP(gaussi*twopi*SUM(bs_env%kpoints_DOS%xkp(:, i_kp)*REAL(bvk_cells(:, i_cell), &
                                                                           dp)))
         END DO
      END DO
      ALLOCATE (coeff_hard_occ(n_h, n_occ, n_kp_scf))
      coeff_hard_occ(:, :, :) = coeff_occ(hard_aos, :, :)
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      cells_per_thread = (n_cells_bvk + n_threads - 1)/n_threads
      k_per_thread = (n_kp + n_threads - 1)/n_threads

      n_batch &
         = MAX(1, &
               MIN(n_own_points, &
                   INT(elements_per_batch/(REAL(MAX(n_steep, n_ao), &
                                                dp)*REAL(MAX(n_kp, n_cells_bvk), dp)))))
      ALLOCATE (phi_R(n_batch, n_ao), phi_cells(n_batch, n_ao, n_cells_3c), psi(n_batch, n_occ), &
                potential_R(n_batch, n_comp, n_cells_bvk), t(n_batch, n_steep, n_kp_scf), &
                t_R(n_batch, n_steep, n_cells_bvk), u(n_batch, n_steep, n_cells_bvk), &
                s(n_batch, n_steep, n_kp))
      ! z(k) ordered by the rank that owns k
      n_own_max = (n_kp + env%num_pe - 1)/env%num_pe
      ALLOCATE (z_send(n_ao*n_steep*n_own_max, env%num_pe), z_own(n_ao*n_steep*n_own_max))
      phi_cells = 0.0_dp
      potential_R = z_zero
      z_send = z_zero
      DO first_l = 1, n_own_points, n_batch
         last_l = MIN(n_own_points, first_l + n_batch - 1)
         n = last_l - first_l + 1
         ! ϕ_μ(k, r_l) of the valence functions; rows after n stay zero
         points_centre(:) = 0.5_dp*(MINVAL(points(:, first_l:last_l), DIM=2) + MAXVAL(points(:, first_l:last_l), DIM=2))
         points_radius = MAXVAL(NORM2(points(:, first_l:last_l) - SPREAD(points_centre, 2, n), DIM=1))
         DO i_R = 1, n_cells_3c
            CALL ao_values_of_full_basis(bs_env, points(:, first_l:last_l), points_centre, points_radius, i_R, &
                                         phi_R(1:n, :))
            phi_R(1:n, hard_aos) = 0.0_dp
            phi_cells(1:n, :, i_R) = phi_R(1:n, :)
            phi_cells(n + 1:, :, i_R) = 0.0_dp
         END DO
         CALL bloch_sums_of_cells(bs_env%kpoints_DOS%xkp(:, 1:n_kp), bs_env%index_to_cell_3c, &
                                  phi_cells, phi_k)
         ! W_lc(R) of the points of this batch
         IF (SIZE(potential_of_compensation, 3) == 1) THEN
            potential_R(1:n, :, 1) = potential_of_compensation(first_l:last_l, :, 1)
         ELSE
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(bloch_phase, first_l, n, n_batch, n_cells_bvk, n_comp, n_kp_scf) &
            !$OMP SHARED(n_own_points, potential_of_compensation, potential_R)
            DO c = 1, n_comp
               CALL zgemm('N', 'N', n, n_cells_bvk, n_kp_scf, z_one, potential_of_compensation(first_l:, c, 1), &
                          n_own_points*n_comp, bloch_phase, n_kp_scf, z_zero, potential_R(:, c, 1), n_batch*n_comp)
            END DO
            !$OMP END PARALLEL DO
         END IF
         ! t(k') = [t1, t2] and t(R)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(coeff_hard_occ, coeff_occ, multipole_occ, n_ao, n_batch, n_ch, n_h) &
         !$OMP SHARED(n_kp_scf, n_occ, phi_k, t) &
         !$OMP PRIVATE(psi)
         DO j_kp = 1, n_kp_scf
            CALL zgemm('N', 'N', n_batch, n_occ, n_ao, z_one, phi_k(:, :, j_kp), n_batch, &
                       coeff_occ(:, :, j_kp), n_ao, &
                       z_zero, psi, n_batch)
            CALL zgemm('N', 'C', n_batch, n_h, n_occ, z_one, psi, n_batch, &
                       coeff_hard_occ(:, :, j_kp), n_h, z_zero, t(:, :, j_kp), n_batch)
            CALL zgemm('N', 'C', n_batch, n_ch, n_occ, z_one, psi, n_batch, &
                       multipole_occ(:, :, j_kp), n_ch, z_zero, t(:, n_h + 1:, j_kp), n_batch)
         END DO
         !$OMP END PARALLEL DO
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(cells_per_thread, n_batch, n_cells_bvk, n_kp_scf, n_steep, phase_forward, t) &
         !$OMP SHARED(t_R) PRIVATE(n_block)
         DO first_block = 1, n_cells_bvk, cells_per_thread
            n_block = MIN(cells_per_thread, n_cells_bvk - first_block + 1)
            CALL zgemm('N', 'N', n_batch*n_steep, n_block, n_kp_scf, z_one, t, n_batch*n_steep, &
                       phase_forward(:, first_block), n_kp_scf, z_zero, t_R(:, 1, first_block), &
                       n_batch*n_steep)
         END DO
         !$OMP END PARALLEL DO
         ! u1_l,ch(R) = W_lc(R) t1_lh(R), u2_lh(R) = Σ_c W_lc(R) t2_l,ch(R)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(ch_comp, ch_hard, n_cells_bvk, n_ch, n_h, potential_R, t_R, u) PRIVATE(i_ch)
         DO i_cell = 1, n_cells_bvk
            u(:, n_ch + 1:, i_cell) = z_zero
            DO i_ch = 1, n_ch
               u(:, i_ch, i_cell) = potential_R(:, ch_comp(i_ch), i_cell)*t_R(:, ch_hard(i_ch), &
                                                                              i_cell)
               u(:, n_ch + ch_hard(i_ch), i_cell) = u(:, n_ch + ch_hard(i_ch), i_cell) &
                                                    + potential_R(:, ch_comp(i_ch), i_cell) &
                                                    *t_R(:, n_h + i_ch, i_cell)
            END DO
         END DO
         !$OMP END PARALLEL DO
         ! s(k) = Σ_R e^{ik·R} u(R) and z(k) = Σ_l ϕ(k, r_l)* s_l(k) for all k
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(k_per_thread, n_batch, n_cells_bvk, n_kp, n_steep, phase_back, s, u) &
         !$OMP PRIVATE(n_block)
         DO first_block = 1, n_kp, k_per_thread
            n_block = MIN(k_per_thread, n_kp - first_block + 1)
            CALL zgemm('N', 'N', n_batch*n_steep, n_block, n_cells_bvk, z_one, u, n_batch*n_steep, &
                       phase_back(:, first_block), n_cells_bvk, z_zero, s(:, 1, first_block), &
                       n_batch*n_steep)
         END DO
         !$OMP END PARALLEL DO
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(env, n_ao, n_batch, n_kp, n_steep, phi_k, s, z_send)
         DO i_kp = 1, n_kp
            CALL zgemm('C', 'N', n_ao, n_steep, n_batch, z_one, phi_k(:, :, i_kp), n_batch, &
                       s(:, :, i_kp), n_batch, z_one, &
                       z_send(1 + n_ao*n_steep*((i_kp - 1)/env%num_pe):, &
                              MODULO(i_kp - 1, env%num_pe) + 1), n_ao)
         END DO
         !$OMP END PARALLEL DO
      END DO
      CALL env%sum_scatter(z_send, z_own, [(n_ao*n_steep*n_own_max, i_local=1, env%num_pe)])

      ! -2 Re Σ_μ C_μn(k)* [z1(k) Q^c C(k) + z2(k) C_h(k)]_μn
      ALLOCATE (b(n_steep, n_ao), y(n_ao, n_ao))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(env, hard_aos, multipole_own, n_ao, n_ch, n_own, n_steep, own_coeff) &
      !$OMP SHARED(sigma_valence_compensation) &
      !$OMP SHARED(z_own) PRIVATE(b, i_kp, y)
      DO i_local = 1, n_own
         i_kp = env%mepos + 1 + (i_local - 1)*env%num_pe
         b(1:n_ch, :) = multipole_own(:, :, i_local)
         b(n_ch + 1:, :) = own_coeff(hard_aos, :, i_local)
         CALL zgemm('N', 'N', n_ao, n_ao, n_steep, z_one, z_own(1 + n_ao*n_steep*(i_local - 1):), &
                    n_ao, b, n_steep, &
                    z_zero, y, n_ao)
         sigma_valence_compensation(:, i_kp) = sigma_valence_compensation(:, i_kp) - &
                                               2.0_dp*REAL(SUM(CONJG(own_coeff(:, :, i_local))*y, &
                                                               DIM=1), KIND=dp)
      END DO
      !$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE valence_compensation_exchange

! **************************************************************************************************
!> \brief F(k) = Σ_R e^{ik·R} F_R for a list of k, as two real matrix products with cos(2π k·R) and
!>        sin(2π k·R), blocks of k on the OpenMP threads.
!> \param k_frac k in fractional coordinates
!> \param cells cells R
!> \param f_cells F_R
!> \param f_k F(k)
! **************************************************************************************************
   SUBROUTINE bloch_sums_of_cells(k_frac, cells, f_cells, f_k)
      REAL(KIND=dp), INTENT(IN)                          :: k_frac(:, :)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: f_cells(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: f_k(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bloch_sums_of_cells'

      INTEGER                                            :: first_k, handle, k_per_thread, n_cells, &
                                                            n_elements, n_k, n_k_block, n_threads
      REAL(KIND=dp), ALLOCATABLE                         :: cos_phase(:, :), f_im(:, :), f_re(:, :), &
                                                            phase(:, :), sin_phase(:, :)

      CALL timeset(routineN, handle)

      n_elements = SIZE(f_cells, 1)*SIZE(f_cells, 2)
      n_cells = SIZE(cells, 2)
      n_k = SIZE(k_frac, 2)
      ALLOCATE (phase(n_cells, n_k), cos_phase(n_cells, n_k), sin_phase(n_cells, n_k))
      phase(:, :) = twopi*MATMUL(TRANSPOSE(REAL(cells, dp)), k_frac)
      cos_phase(:, :) = COS(phase)
      sin_phase(:, :) = SIN(phase)
      ALLOCATE (f_re(n_elements, n_k), f_im(n_elements, n_k))
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      k_per_thread = (n_k + n_threads - 1)/n_threads
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(cos_phase, f_cells, f_im, f_re, k_per_thread, n_cells, n_elements, n_k) &
      !$OMP SHARED(sin_phase) PRIVATE(n_k_block)
      DO first_k = 1, n_k, k_per_thread
         n_k_block = MIN(k_per_thread, n_k - first_k + 1)
         CALL dgemm('N', 'N', n_elements, n_k_block, n_cells, 1.0_dp, f_cells, n_elements, &
                    cos_phase(:, first_k), &
                    n_cells, 0.0_dp, f_re(:, first_k), n_elements)
         CALL dgemm('N', 'N', n_elements, n_k_block, n_cells, 1.0_dp, f_cells, n_elements, &
                    sin_phase(:, first_k), &
                    n_cells, 0.0_dp, f_im(:, first_k), n_elements)
      END DO
      !$OMP END PARALLEL DO
      ALLOCATE (f_k(SIZE(f_cells, 1), SIZE(f_cells, 2), n_k))
      f_k(:, :, :) = RESHAPE(CMPLX(f_re, f_im, KIND=dp), [SIZE(f_cells, 1), SIZE(f_cells, 2), n_k])

      CALL timestop(handle)

   END SUBROUTINE bloch_sums_of_cells

! **************************************************************************************************
!> \brief One-centre expansion of all AO functions around an atom a with steep functions,
!>
!>           ϕ_μ(r - R) = Σ_lm f_μR,lm(|r - R_a|) Y_lm,   l <= l_function,
!>
!>        on the grid of atom_grid_and_coulomb_kernel. The radial functions f_lm of a given l are
!>        stored in an orthonormal radial basis u_lp(r_i): the eigenvectors of Σ_μR,m f f^T with
!>        eigenvalues above eps_radial_basis times the largest one. A local function is (lm, p),
!>        lm = l² + l + m + 1 first.
!> \param bs_env ...
!> \param atom_position R_a
!> \param is_hard steep AO functions of atom a
!> \param l_function ...
!> \param n_radial ...
!> \param radius r_i
!> \param coulomb_kernel K_L(r_i, r_j), L <= 2 l_function
!> \param gaunt ∫ Y_a Y_b Y_LM dΩ
!> \param n_rad number of radial basis functions of l
!> \param radial_basis u_lp(r_i)
!> \param cells cells R with AO functions on the grid of atom a
!> \param valence_cells coefficients of the valence functions of cell R (local function, AO, cell)
!> \param hard coefficients of the steep functions of atom a in cell 0 (local function, AO)
! **************************************************************************************************
   SUBROUTINE one_centre_expansion_of_ao_functions(bs_env, atom_position, is_hard, l_function, &
                                                   n_radial, radius, &
                                                   coulomb_kernel, gaunt, n_rad, radial_basis, &
                                                   cells, valence_cells, hard)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_position(3)
      LOGICAL, INTENT(IN)                                :: is_hard(:)
      INTEGER, INTENT(IN)                                :: l_function, n_radial
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: radius(:), coulomb_kernel(:, :, :), &
                                                            gaunt(:, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: n_rad(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: radial_basis(:, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: cells(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: valence_cells(:, :, :), hard(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'one_centre_expansion_of_ao_functions'
      REAL(KIND=dp), PARAMETER :: eps_hard_round_off = 1.0E-10_dp, eps_radial_basis = 1.0E-14_dp

      INTEGER                                            :: a, b, first_row, handle, i_angular, &
                                                            i_own, i_R, i_radial, i_used, l, lm, &
                                                            n_a, n_angular, n_ao, n_c, n_per_rank
      INTEGER, ALLOCATABLE                               :: cell_is_used(:), used_cells(:)
      LOGICAL, ALLOCATABLE                               :: is_steep(:)
      REAL(KIND=dp), ALLOCATABLE :: eigenvalues(:, :), f(:, :, :), gathered(:, :, :, :), &
         gram(:, :, :), grid_points(:, :), own_cells(:, :, :), unit_vectors(:, :), &
         volume_weights(:), y(:, :), y_lm_weighted(:, :), y_times_y_b(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_ao = bs_env%n_ao
      n_a = (l_function + 1)**2
      ! steep functions of all atoms
      ALLOCATE (is_steep(n_ao), SOURCE=.TRUE.)
      is_steep(bs_env%valence_aos) = .FALSE.
      CALL atom_grid_and_coulomb_kernel(n_radial, 2*l_function, radius, unit_vectors, &
                                        volume_weights, &
                                        y_lm_weighted, coulomb_kernel)
      n_angular = SIZE(unit_vectors, 2)
      ALLOCATE (y(n_angular, n_a), gaunt(n_a, n_a, SIZE(y_lm_weighted, 1)))
      DO a = 1, n_a
         y(:, a) = y_lm_weighted(a, :)/(SQRT(fourpi)*y_lm_weighted(1, :))
      END DO
      ALLOCATE (y_times_y_b(n_angular, n_a))
      DO b = 1, n_a
         DO a = 1, n_a
            y_times_y_b(:, a) = y(:, a)*y(:, b)
         END DO
         gaunt(:, b, :) = MATMUL(TRANSPOSE(y_times_y_b), TRANSPOSE(y_lm_weighted))
      END DO
      WHERE (ABS(gaunt) < 1.0E-12_dp) gaunt = 0.0_dp
      ALLOCATE (grid_points(3, n_radial*n_angular))
      DO i_radial = 1, n_radial
         DO i_angular = 1, n_angular
            grid_points(:, &
                        (i_radial - 1)*n_angular + i_angular) = atom_position &
                                                    + radius(i_radial)*unit_vectors(:, i_angular)
         END DO
      END DO

      ! radial basis of every l
      ALLOCATE (gram(n_radial, n_radial, 0:l_function), eigenvalues(n_radial, 0:l_function), &
                f(n_radial, n_ao, n_a))
      ALLOCATE (cell_is_used(bs_env%nimages_3c), n_rad(0:l_function))
      gram = 0.0_dp
      cell_is_used = 0
      DO i_R = env%mepos + 1, bs_env%nimages_3c, env%num_pe
         CALL radial_functions_of_cell(bs_env, grid_points, atom_position, radius(n_radial), i_R, is_hard, &
                                       y_lm_weighted, f)
         IF (ALL(f == 0.0_dp)) CYCLE
         cell_is_used(i_R) = 1
         DO a = 1, n_a
            l = INT(SQRT(REAL(a - 1, dp)))
            CALL dsyrk('U', 'N', n_radial, n_ao, 1.0_dp, f(:, :, a), n_radial, 1.0_dp, &
                       gram(:, :, l), n_radial)
         END DO
      END DO
      CALL env%sum(gram)
      CALL env%sum(cell_is_used)
      DO l = 0, l_function
         CALL diamat_all(gram(:, :, l), eigenvalues(:, l))
      END DO
      n_rad(:) = COUNT(eigenvalues > eps_radial_basis*MAXVAL(eigenvalues), DIM=1)
      ALLOCATE (radial_basis(n_radial, MAXVAL(n_rad), 0:l_function))
      n_c = 0
      DO l = 0, l_function
         radial_basis(:, 1:n_rad(l), l) = gram(:, n_radial - n_rad(l) + 1:n_radial, l)
         n_c = n_c + (2*l + 1)*n_rad(l)
      END DO

      ! coefficients of the AO functions; each rank computes a block of cells, the blocks are
      ! gathered
      ALLOCATE (used_cells(COUNT(cell_is_used == 1)))
      used_cells(:) = PACK([(i_R, i_R=1, SIZE(cell_is_used))], cell_is_used == 1)
      ALLOCATE (cells(3, SIZE(used_cells)))
      cells(:, :) = bs_env%index_to_cell_3c(:, used_cells)
      n_per_rank = (SIZE(used_cells) + env%num_pe - 1)/env%num_pe
      ALLOCATE (own_cells(n_c, n_ao, n_per_rank), gathered(n_c, n_ao, n_per_rank, env%num_pe), &
                hard(n_c, n_ao))
      own_cells = 0.0_dp
      hard = 0.0_dp
      DO i_used = env%mepos*n_per_rank + 1, MIN(SIZE(used_cells), (env%mepos + 1)*n_per_rank)
         i_own = i_used - env%mepos*n_per_rank
         CALL radial_functions_of_cell(bs_env, grid_points, atom_position, radius(n_radial), used_cells(i_used), &
                                       is_hard, y_lm_weighted, f)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
         !$OMP SHARED(f, i_own, n_a, n_rad, own_cells, radial_basis) &
         !$OMP PRIVATE(first_row, l)
         DO a = 1, n_a
            l = INT(SQRT(REAL(a - 1, dp)))
            first_row = SUM([((2*lm + 1)*n_rad(lm), lm=0, l - 1)]) + (a - l**2 - 1)*n_rad(l) + 1
            own_cells(first_row:first_row + n_rad(l) - 1, :, i_own) = &
               MATMUL(TRANSPOSE(radial_basis(:, 1:n_rad(l), l)), f(:, :, a))
         END DO
         !$OMP END PARALLEL DO
         IF (ALL(cells(:, i_used) == 0)) hard(:, :) = own_cells(:, :, i_own)
         own_cells(:, PACK([(b, b=1, n_ao)], is_steep), i_own) = 0.0_dp
      END DO
      CALL env%allgather(own_cells, gathered)
      ALLOCATE (valence_cells(n_c, n_ao, SIZE(used_cells)))
      valence_cells(:, :, :) = RESHAPE(gathered, SHAPE(valence_cells))
      CALL env%sum(hard)
      hard(:, PACK([(b, b=1, n_ao)],.NOT. is_hard)) = 0.0_dp
      ! a steep function has only the l of its own atom; the other l are round-off of the angular
      ! grid and are set to zero, so that exchange_in_one_centre_functions skips them
      DO b = 1, n_ao
         WHERE (ABS(hard(:, b)) < eps_hard_round_off*MAXVAL(ABS(hard(:, b)))) hard(:, b) = 0.0_dp
      END DO

      CALL timestop(handle)

   END SUBROUTINE one_centre_expansion_of_ao_functions

! **************************************************************************************************
!> \brief Radial functions f_μ,lm(r_i) = 4π Σ_a w_a Y_lm(r̂_a) ϕ_μ(r_i r̂_a - R) of the AO functions
!>        of cell R on the grid of an atom: the valence functions, and in cell 0 the steep
!>        functions of this atom.
!> \param bs_env ...
!> \param grid_points points of the atom grid
!> \param atom_position centre of the atom grid
!> \param grid_radius largest radius of the atom grid
!> \param i_cell cell R, index of index_to_cell_3c
!> \param is_hard steep AO functions of the atom
!> \param y_lm_weighted 4π w_a Y_lm(r̂_a)
!> \param f f_μ,lm(r_i): (radial point, AO, lm)
! **************************************************************************************************
   SUBROUTINE radial_functions_of_cell(bs_env, grid_points, atom_position, grid_radius, i_cell, is_hard, &
                                       y_lm_weighted, f)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :), atom_position(3), &
                                                            grid_radius
      INTEGER, INTENT(IN)                                :: i_cell
      LOGICAL, INTENT(IN)                                :: is_hard(:)
      REAL(KIND=dp), INTENT(IN)                          :: y_lm_weighted(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: f(:, :, :)

      INTEGER                                            :: i_ao, i_atom, i_radial, n_a, n_angular, &
                                                            n_ao
      LOGICAL                                            :: reaches_grid
      LOGICAL, ALLOCATABLE                               :: is_steep(:)
      REAL(KIND=dp)                                      :: cutoff_squared, source_position(3)
      REAL(KIND=dp), ALLOCATABLE                         :: phi(:, :)
      REAL(KIND=dp) :: f_point(SIZE(f, 3), bs_env%n_ao)

      n_ao = bs_env%n_ao
      n_a = SIZE(f, 3)
      n_angular = SIZE(y_lm_weighted, 2)
      f(:, :, :) = 0.0_dp
      reaches_grid = .FALSE.
      DO i_atom = 1, bs_env%n_atom
         CALL position_and_cutoff_of_ao_functions(bs_env, i_atom, i_cell, source_position, cutoff_squared)
         reaches_grid = reaches_grid .OR. NORM2(source_position - atom_position) <= grid_radius + SQRT(cutoff_squared)
      END DO
      IF (.NOT. reaches_grid) RETURN
      ALLOCATE (phi(SIZE(grid_points, 2), n_ao))
      CALL ao_values_of_full_basis(bs_env, grid_points, atom_position, grid_radius, i_cell, phi)
      ALLOCATE (is_steep(n_ao), SOURCE=.TRUE.)
      is_steep(bs_env%valence_aos) = .FALSE.
      DO i_ao = 1, n_ao
         IF (.NOT. is_steep(i_ao)) CYCLE
         IF (is_hard(i_ao) .AND. ALL(bs_env%index_to_cell_3c(:, i_cell) == 0)) CYCLE
         phi(:, i_ao) = 0.0_dp
      END DO
      IF (ALL(phi == 0.0_dp)) RETURN
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(f, n_a, n_angular, n_ao, phi, y_lm_weighted) &
      !$OMP PRIVATE(f_point)
      DO i_radial = 1, SIZE(f, 1)
         CALL dgemm('N', 'N', n_a, n_ao, n_angular, 1.0_dp, y_lm_weighted, SIZE(y_lm_weighted, 1), &
                    phi((i_radial - 1)*n_angular + 1, 1), SIZE(phi, 1), 0.0_dp, f_point, n_a)
         f(i_radial, :, :) = TRANSPOSE(f_point)
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE radial_functions_of_cell

! **************************************************************************************************
!> \brief Values ϕ_μ(r_l - R) of all AO functions (steep and valence) at the points r_l for the cell
!>        R = index_to_cell_3c(:, i_cell); the RI-RS grid itself only knows the valence functions.
!>        Atoms whose functions do not reach the sphere around the points are skipped.
!> \param bs_env ...
!> \param grid_points r_l, indexed (α, l)
!> \param points_centre centre of a sphere that contains all r_l
!> \param points_radius radius of that sphere
!> \param i_cell ...
!> \param ao_values ϕ_μ(r_l - R), indexed (l, μ)
! **************************************************************************************************
   SUBROUTINE ao_values_of_full_basis(bs_env, grid_points, points_centre, points_radius, i_cell, ao_values)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :), points_centre(3), &
                                                            points_radius
      INTEGER, INTENT(IN)                                :: i_cell
      REAL(KIND=dp), INTENT(OUT)                         :: ao_values(:, :)

      INTEGER                                            :: i_atom, i_kind
      REAL(KIND=dp)                                      :: cutoff_squared, source_position(3)
      TYPE(gto_basis_set_type), POINTER                  :: basis

      ao_values(:, :) = 0.0_dp
      DO i_atom = 1, bs_env%n_atom
         CALL position_and_cutoff_of_ao_functions(bs_env, i_atom, i_cell, source_position, cutoff_squared)
         IF (NORM2(source_position - points_centre) > points_radius + SQRT(cutoff_squared)) CYCLE
         i_kind = bs_env%ri_rs%particle_set(i_atom)%atomic_kind%kind_number
         basis => bs_env%basis_set_AO(i_kind)%gto_basis_set
         CALL evaluate_ao_basis_on_grid(ao_values(:, bs_env%i_ao_start_from_atom(i_atom): &
                                                  bs_env%i_ao_end_from_atom(i_atom)), &
                                        grid_points, basis, source_position, bs_env%ri_rs%cell, &
                                        cutoff_squared=cutoff_squared, minimum_image=.FALSE.)
      END DO

   END SUBROUTINE ao_values_of_full_basis

! **************************************************************************************************
!> \brief Position R_A + R of an atom in cell R and the squared radius beyond which its AO functions
!>        are zero
!> \param bs_env ...
!> \param i_atom ...
!> \param i_cell cell R, index of index_to_cell_3c
!> \param source_position R_A + R
!> \param cutoff_squared ...
! **************************************************************************************************
   SUBROUTINE position_and_cutoff_of_ao_functions(bs_env, i_atom, i_cell, source_position, cutoff_squared)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_atom, i_cell
      REAL(KIND=dp), INTENT(OUT)                         :: source_position(3), cutoff_squared

      source_position = pbc(bs_env%ri_rs%particle_set(i_atom)%r, bs_env%ri_rs%cell) + &
                        MATMUL(bs_env%ri_rs%cell%hmat, REAL(bs_env%index_to_cell_3c(:, i_cell), dp))
      ! the steep functions decay faster than the valence functions of the atom
      cutoff_squared = bs_env%ri_rs%radius_ao_per_atom(i_atom)**2
      IF (bs_env%ri_rs%cutoff_radius_ri_ao > 0.0_dp) THEN
         cutoff_squared = bs_env%ri_rs%cutoff_radius_ri_ao**2
      END IF

   END SUBROUTINE position_and_cutoff_of_ao_functions

! **************************************************************************************************
!> \brief Coefficients of the compensation Gaussians c of the atom in the pair densities of a steep
!>        function h of the atom with any function λ in the one-centre expansion,
!>        d^c_hλ = Σ_i O_ic ρ_hλ,lm(r_i) = Σ_x compensation_operator(x, h, c) F_xλ (x local function,
!>        O of compensation_fit_operator, lm of c).
!> \param l_function ...
!> \param n_rad ...
!> \param radial_basis ...
!> \param gaunt ...
!> \param hard coefficients of the steep functions
!> \param hard_aos steep AO functions of the atom
!> \param radial_operator O_ic
!> \param gaussian_lm lm of each c
!> \param compensation_operator ...
! **************************************************************************************************
   SUBROUTINE compensation_operator_in_one_centre_functions(l_function, n_rad, radial_basis, gaunt, hard, &
                                                            hard_aos, radial_operator, gaussian_lm, &
                                                            compensation_operator)
      INTEGER, INTENT(IN)                                :: l_function, n_rad(0:)
      REAL(KIND=dp), INTENT(IN)                          :: radial_basis(:, :, 0:), gaunt(:, :, :), &
                                                            hard(:, :)
      INTEGER, INTENT(IN)                                :: hard_aos(:)
      REAL(KIND=dp), INTENT(IN)                          :: radial_operator(:, :)
      INTEGER, INTENT(IN)                                :: gaussian_lm(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: compensation_operator(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compensation_operator_in_one_centre_functions'

      INTEGER                                            :: a, b, c, handle, i_h, l_a, l_b, &
                                                            first_of((l_function + 1)**2)
      REAL(KIND=dp)                                      :: f_h(SIZE(radial_basis, 1))

      CALL timeset(routineN, handle)

      first_of(1) = 1
      DO a = 2, SIZE(first_of)
         first_of(a) = first_of(a - 1) + n_rad(INT(SQRT(REAL(a - 2, dp))))
      END DO
      ALLOCATE (compensation_operator(SIZE(hard, 1), SIZE(hard, 2), SIZE(gaussian_lm)))
      compensation_operator = 0.0_dp
      DO i_h = 1, SIZE(hard_aos)
         DO a = 1, SIZE(first_of)
            l_a = INT(SQRT(REAL(a - 1, dp)))
            IF (ALL(hard(first_of(a):first_of(a) + n_rad(l_a) - 1, hard_aos(i_h)) == 0.0_dp)) CYCLE
            f_h(:) = MATMUL(radial_basis(:, 1:n_rad(l_a), l_a), &
                            hard(first_of(a):first_of(a) + n_rad(l_a) - 1, hard_aos(i_h)))
            DO c = 1, SIZE(gaussian_lm)
               DO b = 1, SIZE(first_of)
                  IF (gaunt(a, b, gaussian_lm(c)) == 0.0_dp) CYCLE
                  l_b = INT(SQRT(REAL(b - 1, dp)))
                  compensation_operator(first_of(b):first_of(b) + n_rad(l_b) - 1, hard_aos(i_h), c) &
                     = compensation_operator(first_of(b):first_of(b) + n_rad(l_b) - 1, hard_aos(i_h), c) &
                       + gaunt(a, b, gaussian_lm(c))*MATMUL(radial_operator(:, c)*f_h, &
                                                            radial_basis(:, 1:n_rad(l_b), l_b))
               END DO
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE compensation_operator_in_one_centre_functions

! **************************************************************************************************
!> \brief Radial operators O_ic (compensation_fit_operator) of the compensation Gaussians c of one
!>        atom: the Gaussians of the same lm are fitted together.
!> \param radius ...
!> \param coulomb_kernel K_l(r_i, r_j)
!> \param gaussian_lm lm of the Gaussians of the atom
!> \param gaussian_exponent exponents of the Gaussians of the atom
!> \return O_ic
! **************************************************************************************************
   FUNCTION radial_operators_of_atom(radius, coulomb_kernel, gaussian_lm, gaussian_exponent) RESULT(fit_operator)
      REAL(KIND=dp), INTENT(IN)                          :: radius(:), coulomb_kernel(:, :, 0:)
      INTEGER, INTENT(IN)                                :: gaussian_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: gaussian_exponent(:)
      REAL(KIND=dp) :: fit_operator(SIZE(radius), SIZE(gaussian_lm))

      INTEGER                                            :: c, l, lm
      INTEGER, ALLOCATABLE                               :: same_lm(:)

      DO lm = 1, MAXVAL(gaussian_lm)
         IF (.NOT. ANY(gaussian_lm == lm)) CYCLE
         ALLOCATE (same_lm, SOURCE=PACK([(c, c=1, SIZE(gaussian_lm))], gaussian_lm == lm))
         l = INT(SQRT(REAL(lm - 1, dp)))
         fit_operator(:, same_lm) = compensation_fit_operator(radius, coulomb_kernel(:, :, l), l, &
                                                              gaussian_exponent(same_lm))
         DEALLOCATE (same_lm)
      END DO

   END FUNCTION radial_operators_of_atom

! **************************************************************************************************
!> \brief One-centre exchange Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a] of add_sigma_x_of_steep_functions in the
!>        local
!>        functions x = (lm, p) of an atom, for pair densities ρ_1 = ϕ_μ ϕ_λ, ρ_2 = ϕ_ν ϕ_σ,
!>
!>           X_xy^(ss') = - Σ_tt' Σ_LM Σ_x'y' G(a,a',LM) G(b,b',LM) [κ_L(r_i, r_j) D^(tt')_x'y'(r_i,
!>           r_j)],
!>
!>        s, s', t, t' = 1 (valence) or 2 (steep) are the kinds of μ, ν, λ, σ; the product in
!>        brackets is
!>        taken on the radial grid. κ_L = K_L for L > l_c. For L <= l_c the multipole of a pair density
!>        with a steep function is taken out, ρ → (1 - Π_L) ρ with Π_L ρ = γ_L(r) Σ_j m_j ρ(r_j)
!>        (γ_L the radial part of the compensation Gaussian ĝ, m_j = h r_j^(3+L)):
!>        κ_L = K_L (1 - Π_L) if ρ_1 has two valence functions, (1 - Π_L)ᵀ K_L if ρ_2 has, and
!>        K_L - Π_Lᵀ K_L Π_L if both have a steep function. Pairs of two valence pair densities are
!>        RI-RS.
!> \param env ...
!> \param l_function ...
!> \param n_rad ...
!> \param radial_basis ...
!> \param radius ...
!> \param coulomb_kernel K_L(r_i, r_j)
!> \param gaunt ...
!> \param l_compensation largest l l_c of the compensation Gaussians ĝ of the atom
!> \param compensation_exponent exponent β of the compensation Gaussians ĝ of the atom
!> \param has_steep_function local functions that are used by a steep function
!> \param density_matrix D^(tt')
!> \param exchange X^(ss')
! **************************************************************************************************
   SUBROUTINE exchange_in_one_centre_functions(env, l_function, n_rad, radial_basis, radius, &
                                               coulomb_kernel, gaunt, l_compensation, compensation_exponent, &
                                               has_steep_function, density_matrix, exchange)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: l_function, n_rad(0:)
      REAL(KIND=dp), INTENT(IN)                          :: radial_basis(:, :, 0:), radius(:), &
                                                            coulomb_kernel(:, :, 0:), &
                                                            gaunt(:, :, :)
      INTEGER, INTENT(IN)                                :: l_compensation
      REAL(KIND=dp), INTENT(IN)                          :: compensation_exponent
      LOGICAL, INTENT(IN)                                :: has_steep_function(:)
      REAL(KIND=dp), INTENT(IN)                          :: density_matrix(:, :, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: exchange(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_in_one_centre_functions'

      INTEGER :: a, ap, b, bp, first_col(3), first_row(3), handle, i_block, i_out, i_used, j, &
         kernel, l, l_a, l_ap, l_b, l_bp, last_col(3), last_row(3), n_a, n_cols, n_kernels, n_out, &
         n_r, n_rows, n_stack, n_used_blocks(2, 2), s, sp, t, tp
      INTEGER, ALLOCATABLE                               :: out_blocks(:, :), used_blocks(:, :, :, :)
      INTEGER :: stack_offset(0:l_function), last_of((l_function + 1)**2), &
         l_of((l_function + 1)**2), first_of((l_function + 1)**2)
      LOGICAL                                            :: pair1_valence, pair2_valence, used(3)
      REAL(KIND=dp)                                      :: factor, log_step
      REAL(KIND=dp), ALLOCATABLE :: gauss(:), kernel_ss(:, :, :), kernel_vs(:, :, :), &
         m_stacked(:, :, :), moment(:), on_grid(:, :), radial_stack(:, :), u_m(:), v_gauss(:), &
         x(:, :), x_u_b(:, :)

      CALL timeset(routineN, handle)

      n_a = (l_function + 1)**2
      n_r = SIZE(radius)
      log_step = LOG(radius(2)/radius(1))
      DO a = 1, n_a
         l_of(a) = INT(SQRT(REAL(a - 1, dp)))
      END DO
      first_of(1) = 1
      last_of(1) = n_rad(0)
      DO a = 2, n_a
         first_of(a) = last_of(a - 1) + 1
         last_of(a) = first_of(a) + n_rad(l_of(a)) - 1
      END DO

      ALLOCATE (kernel_vs(n_r, n_r, 0:l_compensation), kernel_ss(n_r, n_r, 0:l_compensation), gauss(n_r), &
                moment(n_r), v_gauss(n_r))
      DO l = 0, l_compensation
         gauss(:) = 2.0_dp*compensation_exponent**(l + 1.5_dp)/GAMMA(l + 1.5_dp) &
                    *radius**l*EXP(-compensation_exponent*radius**2)
         moment(:) = log_step*radius**(3 + l)
         v_gauss(:) = MATMUL(coulomb_kernel(:, :, l), gauss)
         DO j = 1, n_r
            kernel_vs(:, j, l) = coulomb_kernel(:, j, l) - v_gauss*moment(j)
            kernel_ss(:, j, l) = coulomb_kernel(:, j, l) - DOT_PRODUCT(gauss, &
                                                                       v_gauss)*moment*moment(j)
         END DO
      END DO

      ! density-matrix blocks (a', b') that are not zero
      ALLOCATE (used_blocks(2, n_a**2, 2, 2))
      n_used_blocks = 0
      DO tp = 1, 2
         DO t = 1, 2
            DO bp = 1, n_a
               DO ap = 1, n_a
                  IF (ANY(density_matrix(first_of(ap):last_of(ap), first_of(bp):last_of(bp), t, &
                                         tp) /= 0.0_dp)) THEN
                     n_used_blocks(t, tp) = n_used_blocks(t, tp) + 1
                     used_blocks(:, n_used_blocks(t, tp), t, tp) = [ap, bp]
                  END IF
               END DO
            END DO
         END DO
      END DO
      ! radial basis functions of all l side by side
      n_stack = SUM(n_rad)
      ALLOCATE (radial_stack(n_r, n_stack))
      DO l = 0, l_function
         stack_offset(l) = SUM(n_rad(0:l - 1))
         radial_stack(:, stack_offset(l) + 1:stack_offset(l) + n_rad(l)) &
            = radial_basis(:, 1:n_rad(l), l)
      END DO

      ! exchange blocks of this rank
      ALLOCATE (out_blocks(4, 4*n_a**2))
      n_out = 0
      i_block = 0
      DO sp = 1, 2
         DO s = 1, 2
            DO b = 1, n_a
               DO a = 1, n_a
                  IF (s == 2 .AND. .NOT. ANY(has_steep_function(first_of(a):last_of(a)))) CYCLE
                  IF (sp == 2 .AND. .NOT. ANY(has_steep_function(first_of(b):last_of(b)))) CYCLE
                  i_block = i_block + 1
                  IF (MODULO(i_block, env%num_pe) /= env%mepos) CYCLE
                  n_out = n_out + 1
                  out_blocks(:, n_out) = [a, b, s, sp]
               END DO
            END DO
         END DO
      END DO
      ! For each L and kernel, the density-matrix blocks are first combined in the radial basis,
      ! M_pq = Σ_a'b' G(a,a',LM) G(b,b',LM) D_a'p,b'q (p, q radial functions of l_a', l_b'),
      ! and brought to the radial grid once: u M uᵀ.
      ALLOCATE (exchange(SIZE(density_matrix, 1), SIZE(density_matrix, 2), 2, 2))
      exchange = 0.0_dp
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
      !$OMP SHARED(coulomb_kernel, density_matrix, exchange, first_of, gaunt, l_compensation) &
      !$OMP SHARED(kernel_ss, kernel_vs, l_function, l_of, last_of, n_a, n_out, n_r, n_rad) &
      !$OMP SHARED(n_stack, n_used_blocks, out_blocks, radial_basis, radial_stack, stack_offset) &
      !$OMP SHARED(used_blocks) &
      !$OMP PRIVATE(A, ap, b, bp, factor, first_col, first_row, i_used, kernel, l, l_a, l_ap, l_b) &
      !$OMP PRIVATE(l_bp) &
      !$OMP PRIVATE(last_col, last_row) &
      !$OMP PRIVATE(m_stacked, n_cols, n_kernels, n_rows, on_grid, pair1_valence, pair2_valence) &
      !$OMP PRIVATE(s, sp, t, tp, u_m, used, x, x_u_b)
      DO i_out = 1, n_out
         a = out_blocks(1, i_out)
         b = out_blocks(2, i_out)
         s = out_blocks(3, i_out)
         sp = out_blocks(4, i_out)
         l_a = l_of(a)
         l_b = l_of(b)
         ALLOCATE (x(n_r, n_r), m_stacked(n_stack, n_stack, 3), u_m(n_stack*n_r), on_grid(n_r, n_r), &
                   x_u_b(n_r, n_rad(l_b)))
         x = 0.0_dp
         m_stacked = 0.0_dp
         DO l = 0, 2*l_function
            ! kernel 1 for L > l_c; for L <= l_c: 1 valence pair density ρ_1, 2 valence ρ_2, 3 both with
            ! a steep function
            n_kernels = 1
            IF (l <= l_compensation) n_kernels = 3
            used = .FALSE.
            first_row = n_stack
            last_row = 1
            first_col = n_stack
            last_col = 1
            DO tp = 1, 2
               DO t = 1, 2
                  pair1_valence = s == 1 .AND. t == 1
                  pair2_valence = sp == 1 .AND. tp == 1
                  IF (pair1_valence .AND. pair2_valence) CYCLE
                  kernel = 1
                  IF (l <= l_compensation .AND. pair2_valence) kernel = 2
                  IF (l <= l_compensation .AND. .NOT. (pair1_valence .OR. pair2_valence)) kernel = 3
                  DO i_used = 1, n_used_blocks(t, tp)
                     ap = used_blocks(1, i_used, t, tp)
                     bp = used_blocks(2, i_used, t, tp)
                     l_ap = l_of(ap)
                     l_bp = l_of(bp)
                     IF (l < ABS(l_a - l_ap) .OR. l > l_a + l_ap .OR. l < ABS(l_b - l_bp) .OR. &
                         l > l_b + l_bp) CYCLE
                     factor = SUM(gaunt(a, ap, l**2 + 1:(l + 1)**2)*gaunt(b, bp, &
                                                                          l**2 + 1:(l + 1)**2))
                     IF (factor == 0.0_dp) CYCLE
                     m_stacked(stack_offset(l_ap) + 1:stack_offset(l_ap) + n_rad(l_ap), &
                               stack_offset(l_bp) + 1:stack_offset(l_bp) + n_rad(l_bp), kernel) &
                        = m_stacked(stack_offset(l_ap) + 1:stack_offset(l_ap) + n_rad(l_ap), &
                                    stack_offset(l_bp) + 1:stack_offset(l_bp) + n_rad(l_bp), &
                                    kernel) &
                          + factor*density_matrix(first_of(ap):last_of(ap), &
                                                  first_of(bp):last_of(bp), t, tp)
                     used(kernel) = .TRUE.
                     ! rows and columns of M that are not zero
                     first_row(kernel) = MIN(first_row(kernel), stack_offset(l_ap) + 1)
                     last_row(kernel) = MAX(last_row(kernel), stack_offset(l_ap) + n_rad(l_ap))
                     first_col(kernel) = MIN(first_col(kernel), stack_offset(l_bp) + 1)
                     last_col(kernel) = MAX(last_col(kernel), stack_offset(l_bp) + n_rad(l_bp))
                  END DO
               END DO
            END DO
            DO kernel = 1, n_kernels
               IF (.NOT. used(kernel)) CYCLE
               ! u M uᵀ with the rows and columns of M that are not zero, the narrower side in the
               ! last product
               n_rows = last_row(kernel) - first_row(kernel) + 1
               n_cols = last_col(kernel) - first_col(kernel) + 1
               IF (n_rows <= n_cols) THEN
                  CALL dgemm('N', 'T', n_rows, n_r, n_cols, 1.0_dp, &
                             m_stacked(first_row(kernel):, first_col(kernel), kernel), n_stack, &
                             radial_stack(:, first_col(kernel)), n_r, 0.0_dp, u_m, n_stack)
                  CALL dgemm('N', 'N', n_r, n_r, n_rows, 1.0_dp, radial_stack(:, first_row(kernel)), &
                             n_r, &
                             u_m, n_stack, 0.0_dp, on_grid, n_r)
               ELSE
                  CALL dgemm('N', 'N', n_r, n_cols, n_rows, 1.0_dp, &
                             radial_stack(:, first_row(kernel)), n_r, &
                             m_stacked(first_row(kernel):, first_col(kernel), kernel), n_stack, &
                             0.0_dp, u_m, n_r)
                  CALL dgemm('N', 'T', n_r, n_r, n_cols, 1.0_dp, u_m, n_r, &
                             radial_stack(:, first_col(kernel)), n_r, 0.0_dp, on_grid, n_r)
               END IF
               IF (l > l_compensation) THEN
                  x(:, :) = x + coulomb_kernel(:, :, l)*on_grid
               ELSE IF (kernel == 1) THEN
                  x(:, :) = x + kernel_vs(:, :, l)*on_grid
               ELSE IF (kernel == 2) THEN
                  x(:, :) = x + TRANSPOSE(kernel_vs(:, :, l))*on_grid
               ELSE
                  x(:, :) = x + kernel_ss(:, :, l)*on_grid
               END IF
               m_stacked(first_row(kernel):last_row(kernel), first_col(kernel):last_col(kernel), kernel) = 0.0_dp
            END DO
         END DO
         ! -u_aᵀ x u_b
         CALL dgemm('N', 'N', n_r, n_rad(l_b), n_r, 1.0_dp, x, n_r, radial_basis(:, :, l_b), n_r, 0.0_dp, &
                    x_u_b, n_r)
         CALL dgemm('T', 'N', n_rad(l_a), n_rad(l_b), n_r, -1.0_dp, radial_basis(:, :, l_a), n_r, x_u_b, n_r, &
                    0.0_dp, exchange(first_of(a), first_of(b), s, sp), SIZE(exchange, 1))
         DEALLOCATE (x, m_stacked, u_m, on_grid, x_u_b)
      END DO
      !$OMP END PARALLEL DO
      CALL env%sum(exchange)

      CALL timestop(handle)

   END SUBROUTINE exchange_in_one_centre_functions

! **************************************************************************************************
!> \brief Coulomb integrals between the RI functions P and compensation Gaussians c at the q of this
!>        rank, in the convention of V_PQ(q) of compute_K_q_from_metric_and_coulomb (K = 0 left out as
!>        in V(q = 0)). For the smooth set a sum over K = q + G,
!>
!>           U_Pc(q) = 1/Ω Σ_(K ≠ 0) 4π/K² f_P(K) f_c(K)*,   f(K) = ∫ e^{iK·r} ϕ(r) dr;
!>
!>        for the fit set U_P,s(c)(q) plus the integrals with the potential of g_c - s(c), which
!>        vanishes outside a sphere around the atom of c (ri_functions_in_potential_of_fit_minus_smooth).
!>        With the fit coefficients of ρᵛ, M(q)⁻¹ Z(q)† ρᵛ, the exchange 2 Re (ρᵛ|ĝ) of
!>        valence_compensation_exchange uses W_lc(q) = Σ_P Z_lP(q) [M(q)⁻¹ U(q)]_Pc of the smooth set.
!> \param bs_env ...
!> \param qs_env atoms, cell and RI basis sets
!> \param with_fit_set columns of the fit set (χ of RPA) before those of the smooth set
!> \param coulomb U_Pc(q) of the AUTO_RI functions P, indexed (P, c, local q of ri_rs_kp)
! **************************************************************************************************
   SUBROUTINE coulomb_of_ri_functions_and_compensation_gaussians(bs_env, qs_env, with_fit_set, coulomb)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: with_fit_set
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: coulomb(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: &
         routineN = 'coulomb_of_ri_functions_and_compensation_gaussians'
      INTEGER, PARAMETER                                 :: K_per_block = 256

      COMPLEX(KIND=dp), ALLOCATABLE                      :: coulomb_ref(:, :), f_comp(:, :), &
                                                            f_ri(:, :), U_Pp(:, :)
      INTEGER                                            :: c, first_K, handle, i_atom, i_cell, i_K, &
                                                            i_q, i_z, iset, n_block, n_fit, n_K, &
                                                            n_ref, n_smooth, nsgf
      INTEGER, ALLOCATABLE                               :: bf_end(:), bf_start(:), cells(:, :), &
                                                            fit_atom(:), fit_lm(:), &
                                                            smooth_atom(:), smooth_lm(:), &
                                                            smooth_of_fit(:)
      REAL(KIND=dp)                                      :: alpha_ri, eta, K, K_max
      REAL(KIND=dp), ALLOCATABLE                         :: atom_positions(:, :), fit_exponent(:), &
                                                            K_vectors(:, :), smooth_exponent(:), &
                                                            t_cells(:, :, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell, particle_set=particles, qs_kind_set=qs_kinds)
      ALLOCATE (atom_positions(3, bs_env%n_atom), bf_start(bs_env%n_atom), bf_end(bs_env%n_atom))
      n_ref = 0
      alpha_ri = 0.0_dp
      DO i_atom = 1, bs_env%n_atom
         atom_positions(:, i_atom) = pbc(particles(i_atom)%r, cell)
         CALL get_qs_kind(qs_kinds(particles(i_atom)%atomic_kind%kind_number), nsgf=nsgf, &
                          basis_set=basis, basis_type="RI_AUX")
         DO iset = 1, basis%nset
            alpha_ri = MAX(alpha_ri, MAXVAL(basis%zet(1:basis%npgf(iset), iset)))
         END DO
         bf_start(i_atom) = n_ref + 1
         n_ref = n_ref + nsgf
         bf_end(i_atom) = n_ref
      END DO
      IF (bs_env%ri_rs_kp%auto_ri%enabled) THEN
         CALL auto_ri_contraction_of_all_atoms(bs_env%ri_rs_kp%auto_ri, U_Pp)
      END IF
      CALL compensation_gaussians_of_atoms(bs_env, smooth_gaussian_set, smooth_atom, smooth_lm, smooth_exponent)
      n_smooth = SIZE(smooth_atom)
      n_fit = 0
      IF (with_fit_set) THEN
         CALL compensation_gaussians_of_atoms(bs_env, fit_gaussian_set, fit_atom, fit_lm, fit_exponent)
         n_fit = SIZE(fit_atom)
         ALLOCATE (smooth_of_fit, SOURCE=smooth_gaussian_of_each_gaussian(smooth_atom, smooth_lm, fit_atom, fit_lm))
         CALL ri_functions_in_potential_of_fit_minus_smooth(bs_env, qs_env, atom_positions, bf_start, n_ref, &
                                                            fit_atom, fit_lm, fit_exponent, &
                                                            smooth_exponent(smooth_of_fit), cells, t_cells)
      END IF
      ALLOCATE (coulomb(bs_env%n_RI, n_fit + n_smooth, SIZE(bs_env%ri_rs_kp%Z_lP_q, 3)), SOURCE=z_zero)
      ALLOCATE (coulomb_ref(n_ref, n_fit + n_smooth), f_ri(n_ref, K_per_block), f_comp(n_smooth, K_per_block))
      ! f_P(K) f_c(K)* decays as exp(-K²/4α - K²/4η) with the RI exponent α: < 1E-16 for
      ! K²/4α + K²/4η > 37, which sets K_max for the steepest α and the RI sets left out at each K
      eta = MAXVAL(smooth_exponent)
      K_max = SQRT(148.0_dp*alpha_ri*eta/(alpha_ri + eta))
      DO i_q = 1, bs_env%ri_rs_kp%nkp
         i_z = bs_env%ri_rs_kp%local_index_of_q(i_q)
         IF (i_z == 0 .OR. MODULO(i_q, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE
         CALL reciprocal_vectors_q_plus_G(bs_env, bs_env%ri_rs_kp%qpoints%xkp(:, i_q), K_max, K_vectors)
         n_K = SIZE(K_vectors, 2)
         coulomb_ref = z_zero
         DO first_K = 1, n_K, K_per_block
            n_block = MIN(K_per_block, n_K - first_K + 1)
            f_comp(:, 1:n_block) = compensation_gaussians_fourier(K_vectors(:, first_K:first_K + n_block - 1), &
                                                                  atom_positions, smooth_atom, smooth_lm, &
                                                                  smooth_exponent)
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
            !$OMP SHARED(bf_end, bf_start, cell, eta, f_comp, f_ri, first_K, K_vectors, n_block, particles) &
            !$OMP SHARED(qs_kinds) PRIVATE(K)
            DO i_K = 1, n_block
               K = NORM2(K_vectors(:, first_K + i_K - 1))
               IF (K < 1.0E-10_dp) THEN
                  f_ri(:, i_K) = z_zero
                  f_comp(:, i_K) = z_zero
                  CYCLE
               END IF
               CALL gaussian_basis_fourier(K_vectors(:, first_K + i_K - 1), particles, qs_kinds, cell, &
                                           "RI_AUX", bf_start, bf_end, f_ri(:, i_K), &
                                           decay_limit=37.0_dp - K**2/(4.0_dp*eta))
               ! 4π/(Ω K²) f_c(K)*
               f_comp(:, i_K) = fourpi/(cell%deth*K**2)*f_comp(:, i_K)
            END DO
            !$OMP END PARALLEL DO
            CALL zgemm('N', 'T', n_ref, n_smooth, n_block, z_one, f_ri, n_ref, f_comp, n_smooth, z_one, &
                       coulomb_ref(:, n_fit + 1), n_ref)
         END DO
         IF (with_fit_set) THEN
            coulomb_ref(:, 1:n_fit) = coulomb_ref(:, n_fit + smooth_of_fit)
            DO i_cell = 1, SIZE(cells, 2)
               coulomb_ref(:, 1:n_fit) = coulomb_ref(:, 1:n_fit) + t_cells(:, :, i_cell)* &
                                         EXP(gaussi*twopi*DOT_PRODUCT(bs_env%ri_rs_kp%qpoints%xkp(:, i_q), &
                                                                      REAL(cells(:, i_cell), dp)))
            END DO
            ! the sum over cells contains K = 0, 4π/(Ω K²) f_P(K) (f_c - f_s(c))(K)* at K → 0 for l = 0
            IF (ALL(ABS(bs_env%ri_rs_kp%qpoints%xkp(:, i_q)) < 1.0E-10_dp)) THEN
               CALL gaussian_basis_fourier([0.0_dp, 0.0_dp, 0.0_dp], particles, qs_kinds, cell, "RI_AUX", &
                                           bf_start, bf_end, f_ri(:, 1))
               DO c = 1, n_fit
                  IF (fit_lm(c) /= 1) CYCLE
                  coulomb_ref(:, c) = coulomb_ref(:, c) - fourpi*SQRT(fourpi)/cell%deth*f_ri(:, 1)* &
                                      (0.25_dp/smooth_exponent(smooth_of_fit(c)) - 0.25_dp/fit_exponent(c))
               END DO
            END IF
         END IF
         IF (ALLOCATED(U_Pp)) THEN
            coulomb(:, :, i_z) = MATMUL(TRANSPOSE(U_Pp), coulomb_ref)
         ELSE
            coulomb(:, :, i_z) = coulomb_ref
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE coulomb_of_ri_functions_and_compensation_gaussians

! **************************************************************************************************
!> \brief Integrals of the RI functions P with the potential of g_c - s(c) (fit Gaussian minus the
!>        smooth Gaussian of the same atom a and lm), which has no multipole and vanishes outside a
!>        sphere around R_a,
!>
!>           t_Pc(R) = ∫ (v_c - v_s(c))(r - R_a) φ_P(r - R_P - R) dr = Σ_i h r_i³ (v_c - v_s(c))(r_i) p_lm(r_i),
!>
!>        on the grid of atom_grid_and_coulomb_kernel around R_a (v of potential_of_compensation_gaussian),
!>        p_lm(r_i) = 4π Σ_a w_a Y_lm(r̂_a) φ_P(R_a + r_i r̂_a - R_P - R). The cells are distributed over
!>        the ranks.
!> \param bs_env ...
!> \param qs_env ...
!> \param atom_positions R_a in the cell
!> \param bf_start first RI function of each atom
!> \param n_ref number of RI functions
!> \param fit_atom ...
!> \param fit_lm ...
!> \param fit_exponent ...
!> \param smooth_exponent exponent of s(c) of each fit Gaussian c
!> \param cells cells R
!> \param t_cells t_Pc(R), indexed (P, c, R)
! **************************************************************************************************
   SUBROUTINE ri_functions_in_potential_of_fit_minus_smooth(bs_env, qs_env, atom_positions, bf_start, n_ref, &
                                                            fit_atom, fit_lm, fit_exponent, smooth_exponent, &
                                                            cells, t_cells)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      INTEGER, INTENT(IN)                                :: bf_start(:), n_ref, fit_atom(:), &
                                                            fit_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: fit_exponent(:), smooth_exponent(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: cells(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: t_cells(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ri_functions_in_potential_of_fit_minus_smooth'

      INTEGER                                            :: c, handle, i_angular, i_atom, i_cell, &
                                                            i_radial, j_atom, l, l_max, n_angular, &
                                                            n_cells, n_lm, n_max(3), n_radial, &
                                                            nsgf, t1, t2, t3
      INTEGER, ALLOCATABLE                               :: atom_fits(:)
      REAL(KIND=dp)                                      :: inv_hmat(3, 3), r_sphere, source(3)
      REAL(KIND=dp), ALLOCATABLE :: coulomb_kernel(:, :, :), grid_points(:, :), potential(:, :), &
         projection(:, :, :), radius(:), unit_vectors(:, :), values(:, :), volume_weights(:), &
         y_lm_weighted(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(mp_para_env_type), POINTER                    :: env
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      CALL get_qs_env(qs_env, qs_kind_set=qs_kinds)
      inv_hmat(:, :) = inv_3x3(bs_env%ri_rs%cell%hmat)
      ! cells of the RI functions that can reach the spheres (r < 8 bohr of the radial grid)
      n_max(:) = CEILING((8.0_dp + MAXVAL(bs_env%ri_rs%radius_ri_per_atom))*NORM2(inv_hmat, DIM=2)) + 1
      n_cells = PRODUCT(2*n_max + 1)
      ALLOCATE (cells(3, n_cells), t_cells(n_ref, SIZE(fit_atom), n_cells))
      i_cell = 0
      DO t1 = -n_max(1), n_max(1)
         DO t2 = -n_max(2), n_max(2)
            DO t3 = -n_max(3), n_max(3)
               i_cell = i_cell + 1
               cells(:, i_cell) = [t1, t2, t3]
            END DO
         END DO
      END DO
      t_cells = 0.0_dp
      DO i_atom = 1, bs_env%n_atom
         IF (.NOT. ANY(fit_atom == i_atom)) CYCLE
         ALLOCATE (atom_fits(COUNT(fit_atom == i_atom)))
         atom_fits(:) = PACK([(c, c=1, SIZE(fit_atom))], fit_atom == i_atom)
         l_max = INT(SQRT(REAL(MAXVAL(fit_lm(atom_fits)) - 1, dp)))
         n_lm = (l_max + 1)**2
         ! angular grid of the one-centre expansion for the RI functions of the other atoms
         CALL atom_grid_and_coulomb_kernel(n_radial_one_centre, l_one_centre, radius, unit_vectors, &
                                           volume_weights, y_lm_weighted, coulomb_kernel)
         ! h r³ (v_c - v_s(c)) on the radial grid, up to the last radius where it is not zero
         ALLOCATE (potential(SIZE(radius), SIZE(atom_fits)))
         DO c = 1, SIZE(atom_fits)
            l = INT(SQRT(REAL(fit_lm(atom_fits(c)) - 1, dp)))
            potential(:, c) = LOG(radius(2)/radius(1))*radius**3* &
                              (potential_of_compensation_gaussian(l, fit_exponent(atom_fits(c)), radius) - &
                               potential_of_compensation_gaussian(l, smooth_exponent(atom_fits(c)), radius))
         END DO
         n_radial = FINDLOC(ANY(ABS(potential) > 1.0E-15_dp*MAXVAL(ABS(potential)), DIM=2), .TRUE., 1, BACK=.TRUE.)
         r_sphere = radius(n_radial)
         n_angular = SIZE(unit_vectors, 2)
         ALLOCATE (grid_points(3, n_radial*n_angular))
         DO i_radial = 1, n_radial
            DO i_angular = 1, n_angular
               grid_points(:, (i_radial - 1)*n_angular + i_angular) = atom_positions(:, i_atom) + &
                                                                      radius(i_radial)*unit_vectors(:, i_angular)
            END DO
         END DO
         DO i_cell = 1, n_cells
            IF (MODULO(i_cell, env%num_pe) /= env%mepos) CYCLE
            DO j_atom = 1, bs_env%n_atom
               source(:) = atom_positions(:, j_atom) + MATMUL(bs_env%ri_rs%cell%hmat, REAL(cells(:, i_cell), dp))
               IF (NORM2(source - atom_positions(:, i_atom)) > r_sphere + bs_env%ri_rs%radius_ri_per_atom(j_atom)) CYCLE
               CALL get_qs_kind(qs_kinds(bs_env%ri_rs%particle_set(j_atom)%atomic_kind%kind_number), &
                                basis_set=basis, basis_type="RI_AUX")
               nsgf = basis%nsgf
               ALLOCATE (values(SIZE(grid_points, 2), nsgf), projection(n_lm, nsgf, n_radial))
               values = 0.0_dp
               CALL evaluate_ao_basis_on_grid(values, grid_points, basis, source, bs_env%ri_rs%cell, &
                                              cutoff_squared=bs_env%ri_rs%radius_ri_per_atom(j_atom)**2, &
                                              minimum_image=.FALSE.)
               DO i_radial = 1, n_radial
                  projection(:, :, i_radial) = MATMUL(y_lm_weighted(1:n_lm, :), &
                                                      values((i_radial - 1)*n_angular + 1:i_radial*n_angular, :))
               END DO
               DO c = 1, SIZE(atom_fits)
                  t_cells(bf_start(j_atom):bf_start(j_atom) + nsgf - 1, atom_fits(c), i_cell) = &
                     MATMUL(projection(fit_lm(atom_fits(c)), :, :), potential(1:n_radial, c))
               END DO
               DEALLOCATE (values, projection)
            END DO
         END DO
         DEALLOCATE (atom_fits, potential, grid_points)
      END DO
      CALL env%sum(t_cells)

      CALL timestop(handle)

   END SUBROUTINE ri_functions_in_potential_of_fit_minus_smooth

! **************************************************************************************************
!> \brief Grids around the atoms a with steep functions and the potential of ĝ - ŝ (exchange minus
!>        smooth set of compensation_gaussians_of_atoms) at their points, times the quadrature weight,
!>
!>           W_jc = w_j (v_c - v_s(c))(|r_j - R_a|) Y_lm(r̂_j - R_a)   for c of atom a,
!>
!>        zero for c of the other atoms (v of potential_of_compensation_gaussian). Radial
!>        Gauss-Legendre points r = r_a t² up to r_a = 6/√η_a, where the potential of the smooth
!>        Gaussian equals that of a point multipole to 1E-11, times a Lebedev grid. The points are
!>        distributed over the ranks.
!> \param bs_env ...
!> \param atom_positions R_a
!> \param exchange_atom atom of each compensation Gaussian c of ĝ
!> \param exchange_lm lm of each c
!> \param exchange_exponent exponent β of each c
!> \param smooth_exponent exponent η of the smooth Gaussian s(c) of each c
!> \param points r_j of this rank
!> \param potential W_jc, indexed (j, c, 1)
! **************************************************************************************************
   SUBROUTINE atom_grids_in_potential_of_exchange_minus_smooth(bs_env, atom_positions, exchange_atom, exchange_lm, &
                                                               exchange_exponent, smooth_exponent, points, potential)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      INTEGER, INTENT(IN)                                :: exchange_atom(:), exchange_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: exchange_exponent(:), smooth_exponent(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: points(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: potential(:, :, :)

      INTEGER                                            :: c, i_angular, i_atom, i_point, i_radial, &
                                                            j, l, lebedev_number, m, n_angular, &
                                                            n_points
      INTEGER, ALLOCATABLE                               :: atom_gaussians(:)
      REAL(KIND=dp)                                      :: r_sphere
      REAL(KIND=dp), ALLOCATABLE                         :: nodes(:), radial_weight(:), radius(:), &
                                                            v(:, :), weights(:), y(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      env => bs_env%para_env
      IF (.NOT. ASSOCIATED(lebedev_grid(1)%r)) CALL init_lebedev_grids()
      lebedev_number = get_number_of_lebedev_grid(l=l_angular_atom_grid)
      n_angular = lebedev_grid(lebedev_number)%n
      ALLOCATE (nodes(n_radial_atom_grid), weights(n_radial_atom_grid), y(MAXVAL(exchange_lm), n_angular))
      ALLOCATE (radius(n_radial_atom_grid), radial_weight(n_radial_atom_grid))
      CALL gauss_legendre(n_radial_atom_grid, nodes, weights)
      DO c = 1, SIZE(y, 1)
         l = INT(SQRT(REAL(c - 1, dp)))
         m = c - l**2 - l - 1
         CALL y_lm(lebedev_grid(lebedev_number)%r(:, 1:n_angular), y(c, :), l, m)
      END DO
      n_points = COUNT([(ANY(exchange_atom == i_atom), i_atom=1, bs_env%n_atom)])*n_radial_atom_grid*n_angular
      ALLOCATE (points(3, (n_points - env%mepos + env%num_pe - 1)/env%num_pe))
      ALLOCATE (potential(SIZE(points, 2), SIZE(exchange_atom), 1), SOURCE=z_zero)
      i_point = 0
      j = 0
      DO i_atom = 1, bs_env%n_atom
         IF (.NOT. ANY(exchange_atom == i_atom)) CYCLE
         ALLOCATE (atom_gaussians, SOURCE=PACK([(c, c=1, SIZE(exchange_atom))], exchange_atom == i_atom))
         r_sphere = 6.0_dp/SQRT(smooth_exponent(atom_gaussians(1)))
         ! r = r_a t², t = (x + 1)/2: dr = r_a t w_x
         radius(:) = r_sphere*(0.5_dp*(nodes + 1.0_dp))**2
         radial_weight(:) = fourpi*radius**2*r_sphere*0.5_dp*(nodes + 1.0_dp)*weights
         ALLOCATE (v(n_radial_atom_grid, SIZE(atom_gaussians)))
         DO c = 1, SIZE(atom_gaussians)
            l = INT(SQRT(REAL(exchange_lm(atom_gaussians(c)) - 1, dp)))
            v(:, c) = radial_weight*(potential_of_compensation_gaussian(l, exchange_exponent(atom_gaussians(c)), radius) - &
                                     potential_of_compensation_gaussian(l, smooth_exponent(atom_gaussians(c)), radius))
         END DO
         DO i_radial = 1, n_radial_atom_grid
            DO i_angular = 1, n_angular
               i_point = i_point + 1
               IF (MODULO(i_point - 1, env%num_pe) /= env%mepos) CYCLE
               j = j + 1
               points(:, j) = atom_positions(:, i_atom) + radius(i_radial)*lebedev_grid(lebedev_number)%r(:, i_angular)
               DO c = 1, SIZE(atom_gaussians)
                  potential(j, atom_gaussians(c), 1) = lebedev_grid(lebedev_number)%w(i_angular)*v(i_radial, c)* &
                                                       y(exchange_lm(atom_gaussians(c)), i_angular)
               END DO
            END DO
         END DO
         DEALLOCATE (atom_gaussians, v)
      END DO

   END SUBROUTINE atom_grids_in_potential_of_exchange_minus_smooth

! **************************************************************************************************
!> \brief Logarithmic radial grid r_i = r_min exp((i-1) h), r_min = 1E-6, r_max = 8 bohr, times a
!>        Lebedev grid exact up to l = 2 l_max + 9, and the radial Coulomb kernel of the multipole
!>        expansion,
!>
!>           ∫dr F(r) = Σ_i Σ_a h r_i³ 4π w_a F(r_i r̂_a),   f_lm(r_i) = 4π Σ_a w_a Y_lm(r̂_a) f(r_i
!>           r̂_a),
!>           K_l(r_i, r_j) = 4π/(2l+1) h² r_i³ r_j³ r_<^l/r_>^(l+1).
!> \param n_radial ...
!> \param l_max ...
!> \param radius r_i
!> \param unit_vectors r̂_a
!> \param volume_weights h r_i³ 4π w_a, index (i-1) n_angular + a
!> \param y_lm_weighted 4π w_a Y_lm(r̂_a), lm = l² + l + m + 1
!> \param coulomb_kernel K_l(r_i, r_j)
! **************************************************************************************************
   SUBROUTINE atom_grid_and_coulomb_kernel(n_radial, l_max, radius, unit_vectors, volume_weights, &
                                           y_lm_weighted, coulomb_kernel)
      INTEGER, INTENT(IN)                                :: n_radial, l_max
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: radius(:), unit_vectors(:, :), &
                                                            volume_weights(:), &
                                                            y_lm_weighted(:, :), &
                                                            coulomb_kernel(:, :, :)

      REAL(KIND=dp), PARAMETER                           :: r_max = 8.0_dp, r_min = 1.0E-6_dp

      INTEGER                                            :: i_lm, i_radial, j_radial, l, &
                                                            lebedev_number, m, n_angular
      REAL(KIND=dp)                                      :: log_step

      IF (.NOT. ASSOCIATED(lebedev_grid(1)%r)) CALL init_lebedev_grids()
      lebedev_number = get_number_of_lebedev_grid(l=2*l_max + 9)
      n_angular = lebedev_grid(lebedev_number)%n
      ALLOCATE (unit_vectors(3, n_angular))
      unit_vectors(:, :) = lebedev_grid(lebedev_number)%r(:, 1:n_angular)

      log_step = LOG(r_max/r_min)/REAL(n_radial - 1, dp)
      ALLOCATE (radius(n_radial), volume_weights(n_radial*n_angular))
      DO i_radial = 1, n_radial
         radius(i_radial) = r_min*EXP(REAL(i_radial - 1, dp)*log_step)
         volume_weights((i_radial - 1)*n_angular + 1:i_radial*n_angular) = &
            log_step*radius(i_radial)**3*fourpi*lebedev_grid(lebedev_number)%w(1:n_angular)
      END DO
      ALLOCATE (coulomb_kernel(n_radial, n_radial, 0:l_max))
      DO l = 0, l_max
         DO j_radial = 1, n_radial
            DO i_radial = 1, n_radial
               coulomb_kernel(i_radial, j_radial, l) = &
                  fourpi/REAL(2*l + 1, dp)*log_step**2*radius(i_radial)**3*radius(j_radial)**3* &
                  (MIN(radius(i_radial), radius(j_radial))/MAX(radius(i_radial), &
                                                               radius(j_radial)))**l/ &
                  MAX(radius(i_radial), radius(j_radial))
            END DO
         END DO
      END DO
      ALLOCATE (y_lm_weighted((l_max + 1)**2, n_angular))
      i_lm = 0
      DO l = 0, l_max
         DO m = -l, l
            i_lm = i_lm + 1
            CALL y_lm(unit_vectors, y_lm_weighted(i_lm, :), l, m)
            y_lm_weighted(i_lm, :) &
               = fourpi*lebedev_grid(lebedev_number)%w(1:n_angular)*y_lm_weighted(i_lm, :)
         END DO
      END DO

   END SUBROUTINE atom_grid_and_coulomb_kernel

! **************************************************************************************************
!> \brief Coulomb matrix of periodic compensation Gaussians at q, the G = 0 term dropped at q = 0,
!>
!>           (g_c|g_c') = 1/Ω Σ_(K = q+G) 4π/K² g̃_c(K)* g̃_c'(K).
!> \param bs_env ...
!> \param atom_positions ...
!> \param q_frac q in units of the reciprocal lattice vectors
!> \param gaussian_atom ...
!> \param gaussian_lm ...
!> \param gaussian_exponent ...
!> \param coulomb (g_c|g_c')
! **************************************************************************************************
   SUBROUTINE compensation_coulomb_matrix(bs_env, atom_positions, q_frac, gaussian_atom, gaussian_lm, &
                                          gaussian_exponent, coulomb)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :), q_frac(3)
      INTEGER, INTENT(IN)                                :: gaussian_atom(:), gaussian_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: gaussian_exponent(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT)          :: coulomb(:, :)

      INTEGER, PARAMETER                                 :: K_per_block = 256

      COMPLEX(KIND=dp), ALLOCATABLE                      :: g_tilde(:, :), g_weighted(:, :)
      INTEGER                                            :: first_K, i_K, n_block, n_comp
      REAL(KIND=dp)                                      :: K
      REAL(KIND=dp), ALLOCATABLE                         :: K_vectors(:, :)

      n_comp = SIZE(gaussian_atom)
      ! exp(-K²/2β) < 1E-16 for K² > 76 β
      CALL reciprocal_vectors_q_plus_G(bs_env, q_frac, SQRT(76.0_dp*MAXVAL(gaussian_exponent)), K_vectors)
      ALLOCATE (g_tilde(n_comp, K_per_block), g_weighted(n_comp, K_per_block))
      coulomb(:, :) = z_zero
      DO first_K = 1, SIZE(K_vectors, 2), K_per_block
         n_block = MIN(K_per_block, SIZE(K_vectors, 2) - first_K + 1)
         g_tilde(:, 1:n_block) = compensation_gaussians_fourier(K_vectors(:, first_K:first_K + n_block - 1), &
                                                                atom_positions, gaussian_atom, gaussian_lm, &
                                                                gaussian_exponent)
         DO i_K = 1, n_block
            K = NORM2(K_vectors(:, first_K + i_K - 1))
            IF (K < 1.0E-10_dp) THEN
               g_tilde(:, i_K) = z_zero
               g_weighted(:, i_K) = z_zero
            ELSE
               g_weighted(:, i_K) = fourpi/(bs_env%ri_rs%cell%deth*K**2)*CONJG(g_tilde(:, i_K))
            END IF
         END DO
         ! (g_c|g_c') = Σ_K 4π/(Ω K²) g̃_c(K)* g̃_c'(K)
         CALL zgemm('N', 'T', n_comp, n_comp, n_block, z_one, g_weighted, n_comp, g_tilde, n_comp, z_one, &
                    coulomb, n_comp)
      END DO

   END SUBROUTINE compensation_coulomb_matrix

! **************************************************************************************************
!> \brief All K = q + G with |K| < K_max, Cartesian.
!> \param bs_env ...
!> \param q_frac q in units of the reciprocal lattice vectors
!> \param K_max ...
!> \param K_vectors ...
! **************************************************************************************************
   SUBROUTINE reciprocal_vectors_q_plus_G(bs_env, q_frac, K_max, K_vectors)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: q_frac(3), K_max
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: K_vectors(:, :)

      INTEGER                                            :: g1, g2, g3, n, n_max(3)
      REAL(KIND=dp)                                      :: K(3), recip(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: K_all(:, :)

      recip(:, :) = twopi*TRANSPOSE(inv_3x3(bs_env%ri_rs%cell%hmat))
      ! |G_i| <= |K| |row i of recip⁻¹| = |K| |column i of hmat|/2π
      n_max(:) = CEILING((K_max + NORM2(MATMUL(recip, q_frac)))*NORM2(bs_env%ri_rs%cell%hmat, &
                                                                      DIM=1)/twopi) + 1
      ALLOCATE (K_all(3, PRODUCT(2*n_max + 1)))
      n = 0
      DO g1 = -n_max(1), n_max(1)
         DO g2 = -n_max(2), n_max(2)
            DO g3 = -n_max(3), n_max(3)
               K(:) = MATMUL(recip, q_frac + REAL([g1, g2, g3], dp))
               IF (NORM2(K) > K_max) CYCLE
               n = n + 1
               K_all(:, n) = K
            END DO
         END DO
      END DO
      ALLOCATE (K_vectors(3, n))
      K_vectors(:, :) = K_all(:, 1:n)

   END SUBROUTINE reciprocal_vectors_q_plus_G

! **************************************************************************************************
!> \brief Madelung constant v_M of the Born-von Kármán supercell (N_1 a_1, N_2 a_2, N_3 a_3) of the
!>        k mesh: minus the Ewald potential of a point charge in a neutralising background at its
!>        own position. The q → 0 limit of the exchange of a pair density with charge c is -v_M
!>        |c|².
!> \param bs_env ...
!> \return ...
! **************************************************************************************************
   FUNCTION madelung_constant_of_bvk_supercell(bs_env) RESULT(madelung)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp)                                      :: madelung

      REAL(KIND=dp), PARAMETER                           :: eta = 0.05_dp

      INTEGER                                            :: i, n_max(3), t1, t2, t3
      REAL(KIND=dp)                                      :: G(3), L(3), lattice(3, 3), recip(3, 3), &
                                                            volume

      DO i = 1, 3
         lattice(:, i) = bs_env%ri_rs%cell%hmat(:, i)*REAL(bs_env%kpoints_scf_desymm%nkp_grid(i), &
                                                           dp)
      END DO
      volume = ABS(bs_env%ri_rs%cell%deth)*REAL(PRODUCT(bs_env%kpoints_scf_desymm%nkp_grid), dp)
      recip(:, :) = twopi*TRANSPOSE(inv_3x3(lattice))
      madelung = 2.0_dp*SQRT(eta/pi) + pi/(eta*volume)
      ! erfc(√η L)/L < 1E-16 for L > 6.3/√η; exp(-G²/4η) < 1E-16 for G > 2√(37η)
      n_max(:) = CEILING(6.3_dp/SQRT(eta)*NORM2(inv_3x3(lattice), DIM=2)) + 1
      DO t1 = -n_max(1), n_max(1)
         DO t2 = -n_max(2), n_max(2)
            DO t3 = -n_max(3), n_max(3)
               IF (ALL([t1, t2, t3] == 0)) CYCLE
               L(:) = MATMUL(lattice, REAL([t1, t2, t3], dp))
               madelung = madelung - ERFC(SQRT(eta)*NORM2(L))/NORM2(L)
            END DO
         END DO
      END DO
      n_max(:) = CEILING(2.0_dp*SQRT(37.0_dp*eta)*NORM2(lattice, DIM=1)/twopi) + 1
      DO t1 = -n_max(1), n_max(1)
         DO t2 = -n_max(2), n_max(2)
            DO t3 = -n_max(3), n_max(3)
               IF (ALL([t1, t2, t3] == 0)) CYCLE
               G(:) = MATMUL(recip, REAL([t1, t2, t3], dp))
               madelung = madelung - fourpi/volume*EXP(-SUM(G**2)/(4.0_dp*eta))/SUM(G**2)
            END DO
         END DO
      END DO

   END FUNCTION madelung_constant_of_bvk_supercell

! **************************************************************************************************
!> \brief Compensation Gaussians of the atoms a with steep (core) functions, unit multipole,
!>
!>           g(r) = 2β^(l+3/2)/Γ(l+3/2) r^l exp(-β r²) Y_lm(r̂),   ∫ r^l Y_lm g = 1,
!>
!>        for l <= l_a = max(2, l_core + l_basis + 1) (l_core, l_basis largest l of the steep and of
!>        all functions of a), ordered by atom, l, m and exponent. The smooth set has one Gaussian per
!>        (a, l, m) with η_a = smooth_exponent_times_distance2/d_a² (d_a distance to the nearest other
!>        atom or image). The fit set of the core pair densities in χ has per (a, l, m) the
!>        even-tempered exponents β from α_min/2 to 2 α_max of the steep exponents α of a. The exchange
!>        set ĝ of Σˣ has one Gaussian per (a, l, m) with β = 4 α_min, more compact than the steep functions.
!> \param bs_env ...
!> \param gaussian_set smooth_gaussian_set, fit_gaussian_set or exchange_gaussian_set
!> \param gaussian_atom atom a of each Gaussian
!> \param gaussian_lm lm = l² + l + m + 1 of each Gaussian
!> \param gaussian_exponent β of each Gaussian
! **************************************************************************************************
   SUBROUTINE compensation_gaussians_of_atoms(bs_env, gaussian_set, gaussian_atom, gaussian_lm, gaussian_exponent)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: gaussian_set
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: gaussian_atom(:), gaussian_lm(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: gaussian_exponent(:)

      INTEGER                                            :: i_atom, i_exp, iset, j_atom, l_core, &
                                                            l_max, lm, n, n_exp, pass, t1, t2, t3
      LOGICAL, ALLOCATABLE                               :: is_steep(:)
      REAL(KIND=dp)                                      :: alpha_max, alpha_min, distance
      REAL(KIND=dp), ALLOCATABLE                         :: exponents(:)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(KIND=dp)                                      :: positions(3, bs_env%n_atom)

      ALLOCATE (is_steep(bs_env%n_ao), SOURCE=.TRUE.)
      is_steep(bs_env%valence_aos) = .FALSE.
      DO i_atom = 1, bs_env%n_atom
         positions(:, i_atom) = pbc(bs_env%ri_rs%particle_set(i_atom)%r, bs_env%ri_rs%cell)
      END DO
      ! first pass: number of Gaussians, second pass: the Gaussians
      DO pass = 1, 2
         n = 0
         DO i_atom = 1, bs_env%n_atom
            basis => bs_env%basis_set_AO(bs_env%ri_rs%particle_set(i_atom)%atomic_kind%kind_number)%gto_basis_set
            alpha_min = HUGE(1.0_dp)
            alpha_max = 0.0_dp
            l_core = -1
            DO iset = 1, basis%nset
               IF (.NOT. is_steep(bs_env%i_ao_start_from_atom(i_atom) + basis%first_sgf(1, iset) - 1)) CYCLE
               alpha_min = MIN(alpha_min, MINVAL(basis%zet(1:basis%npgf(iset), iset)))
               alpha_max = MAX(alpha_max, MAXVAL(basis%zet(1:basis%npgf(iset), iset)))
               l_core = MAX(l_core, basis%lmax(iset))
            END DO
            IF (l_core < 0) CYCLE
            l_max = MAX(2, l_core + MAXVAL(basis%lmax) + 1)
            CPASSERT(l_max <= l_one_centre)
            SELECT CASE (gaussian_set)
            CASE (smooth_gaussian_set)
               distance = HUGE(1.0_dp)
               DO j_atom = 1, bs_env%n_atom
                  DO t1 = -2, 2
                     DO t2 = -2, 2
                        DO t3 = -2, 2
                           IF (j_atom == i_atom .AND. ALL([t1, t2, t3] == 0)) CYCLE
                           distance = MIN(distance, NORM2(positions(:, j_atom) - positions(:, i_atom) + &
                                                          MATMUL(bs_env%ri_rs%cell%hmat, REAL([t1, t2, t3], dp))))
                        END DO
                     END DO
                  END DO
               END DO
               ALLOCATE (exponents, SOURCE=[smooth_exponent_times_distance2/distance**2])
            CASE (exchange_gaussian_set)
               ALLOCATE (exponents, SOURCE=[exchange_exponent_over_alpha_min*alpha_min])
            CASE (fit_gaussian_set)
               n_exp = FLOOR(LOG(4.0_dp*alpha_max/alpha_min)/LOG(fit_exponent_ratio) + 1.0E-6_dp) + 1
               ALLOCATE (exponents, SOURCE=[(0.5_dp*alpha_min*fit_exponent_ratio**i_exp, i_exp=0, n_exp - 1)])
            END SELECT
            DO lm = 1, (l_max + 1)**2
               IF (pass == 2) THEN
                  gaussian_atom(n + 1:n + SIZE(exponents)) = i_atom
                  gaussian_lm(n + 1:n + SIZE(exponents)) = lm
                  gaussian_exponent(n + 1:n + SIZE(exponents)) = exponents
               END IF
               n = n + SIZE(exponents)
            END DO
            DEALLOCATE (exponents)
         END DO
         IF (pass == 1) ALLOCATE (gaussian_atom(n), gaussian_lm(n), gaussian_exponent(n))
      END DO

   END SUBROUTINE compensation_gaussians_of_atoms

! **************************************************************************************************
!> \brief Radial operator of the compensation Gaussians of one (a, l, m) on the radial grid,
!>        d_j = Σ_i O_ij ρ(r_i) for the radial part ρ(r) of the lm component of a pair density.
!>        One Gaussian: the multipole, O_i = h r_i^(3+l). Several: the Coulomb fit of ρ with the exact
!>        multipole Σ_j d_j = Q (Lagrange multiplier),
!>
!>           O = W S⁻¹ + (μ - W S⁻¹ m)(S⁻¹ m)ᵀ/(mᵀ S⁻¹ m),   W = K_l γ, S = γᵀ K_l γ, μ_i = h r_i^(3+l),
!>
!>        γ_j(r_i) the radial Gaussians, K_l the radial Coulomb kernel, m = (1, ..., 1).
!> \param radius r_i
!> \param coulomb_kernel K_l(r_i, r_j) of this l
!> \param l ...
!> \param exponents β_j
!> \return O_ij
! **************************************************************************************************
   FUNCTION compensation_fit_operator(radius, coulomb_kernel, l, exponents) RESULT(fit_operator)
      REAL(KIND=dp), INTENT(IN)                          :: radius(:), coulomb_kernel(:, :)
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp), INTENT(IN)                          :: exponents(:)
      REAL(KIND=dp) :: fit_operator(SIZE(radius), SIZE(exponents))

      INTEGER                                            :: j, n
      REAL(KIND=dp) :: w_s_inv(SIZE(radius), SIZE(exponents)), w(SIZE(radius), SIZE(exponents)), &
         s_inv_m(SIZE(exponents)), s_inv(SIZE(exponents), SIZE(exponents)), &
         s(SIZE(exponents), SIZE(exponents)), moment(SIZE(radius)), &
         gauss(SIZE(radius), SIZE(exponents)), eigenvalues(SIZE(exponents))

      n = SIZE(exponents)
      moment(:) = LOG(radius(2)/radius(1))*radius**(3 + l)
      IF (n == 1) THEN
         fit_operator(:, 1) = moment
         RETURN
      END IF
      DO j = 1, n
         gauss(:, j) = 2.0_dp*exponents(j)**(l + 1.5_dp)/GAMMA(l + 1.5_dp)*radius**l*EXP(-exponents(j)*radius**2)
      END DO
      w(:, :) = MATMUL(coulomb_kernel, gauss)
      s(:, :) = MATMUL(TRANSPOSE(gauss), w)
      CALL diamat_all(s, eigenvalues)
      s_inv = 0.0_dp
      DO j = 1, n
         IF (eigenvalues(j) < 1.0E-14_dp*MAXVAL(eigenvalues)) CYCLE
         s_inv(:, :) = s_inv + SPREAD(s(:, j), 2, n)*SPREAD(s(:, j), 1, n)/eigenvalues(j)
      END DO
      w_s_inv(:, :) = MATMUL(w, s_inv)
      s_inv_m(:) = SUM(s_inv, DIM=2)
      fit_operator(:, :) = w_s_inv + SPREAD(moment - SUM(w_s_inv, DIM=2), 2, n)*SPREAD(s_inv_m, 1, SIZE(radius))/SUM(s_inv_m)

   END FUNCTION compensation_fit_operator

! **************************************************************************************************
!> \brief Radial part v(r) of the potential v(r) Y_lm(r̂) of a compensation Gaussian with unit
!>        multipole (compensation_gaussians_of_atoms), from the regularized incomplete gamma function P,
!>
!>           v(r) = 4π/(2l+1) [r^-(l+1) P(l+3/2, βr²) + r^l β^(l+1/2) exp(-βr²)/Γ(l+3/2)].
!> \param l ...
!> \param beta ...
!> \param radius ...
!> \return v(r)
! **************************************************************************************************
   PURE FUNCTION potential_of_compensation_gaussian(l, beta, radius) RESULT(potential)
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp), INTENT(IN)                          :: beta, radius(:)
      REAL(KIND=dp)                                      :: potential(SIZE(radius))

      INTEGER                                            :: i, n
      REAL(KIND=dp)                                      :: a, incomplete_gamma, term, x

      a = l + 1.5_dp
      DO i = 1, SIZE(radius)
         x = beta*radius(i)**2
         IF (x < a + 40.0_dp) THEN
            ! P(a, x) = x^a e^{-x} Σ_n x^n/Γ(a+n+1)
            term = EXP(a*LOG(x) - x - LOG_GAMMA(a + 1.0_dp))
            incomplete_gamma = term
            DO n = 1, 500
               term = term*x/(a + n)
               incomplete_gamma = incomplete_gamma + term
               IF (term < 1.0E-17_dp*incomplete_gamma) EXIT
            END DO
         ELSE
            incomplete_gamma = 1.0_dp
         END IF
         potential(i) = fourpi/REAL(2*l + 1, dp)*(incomplete_gamma/radius(i)**(l + 1) + &
                                                  radius(i)**l*beta**(l + 0.5_dp)*EXP(-x)/GAMMA(a))
      END DO

   END FUNCTION potential_of_compensation_gaussian

! **************************************************************************************************
!> \brief Coulomb integral (g_α|g_β) of two compensation Gaussians with the same centre and lm,
!>
!>           (g_α|g_β) = 4 Γ(l+1/2)/((2l+1)!!)² ((α+β)/(4αβ))^-(l+1/2).
!> \param l ...
!> \param alpha ...
!> \param beta ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION coulomb_of_gaussians_on_one_centre(l, alpha, beta) RESULT(coulomb)
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp), INTENT(IN)                          :: alpha, beta
      REAL(KIND=dp)                                      :: coulomb

      INTEGER                                            :: i

      coulomb = 4.0_dp*GAMMA(l + 0.5_dp)/PRODUCT([(REAL(2*i + 1, dp), i=0, l)])**2* &
                ((alpha + beta)/(4.0_dp*alpha*beta))**(-(l + 0.5_dp))

   END FUNCTION coulomb_of_gaussians_on_one_centre

! **************************************************************************************************
!> \brief Fourier transforms of compensation Gaussians g_c(r - R_a) (compensation_gaussians_of_atoms),
!>
!>           g̃_c(K) = ∫ e^{-iK·r} g_c(r - R_a) dr = (-i)^l 4π Y_lm(K̂) K^l exp(-K²/4β)/(2l+1)!! e^{-iK·R_a}.
!> \param K_vectors K, indexed (Cartesian direction, K)
!> \param atom_positions R_a
!> \param gaussian_atom ...
!> \param gaussian_lm ...
!> \param gaussian_exponent ...
!> \return g̃_c(K), indexed (c, K)
! **************************************************************************************************
   FUNCTION compensation_gaussians_fourier(K_vectors, atom_positions, gaussian_atom, gaussian_lm, &
                                           gaussian_exponent) RESULT(g)
      REAL(KIND=dp), INTENT(IN)                          :: K_vectors(:, :), atom_positions(:, :)
      INTEGER, INTENT(IN)                                :: gaussian_atom(:), gaussian_lm(:)
      REAL(KIND=dp), INTENT(IN)                          :: gaussian_exponent(:)
      COMPLEX(KIND=dp) :: g(SIZE(gaussian_atom), SIZE(K_vectors, 2))

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phase(:, :), y_K(:, :)
      INTEGER                                            :: c, i, l, lm, m
      REAL(KIND=dp)                                      :: y(SIZE(K_vectors, 2)), &
                                                            K_hat(3, SIZE(K_vectors, 2)), &
                                                            K(SIZE(K_vectors, 2))

      K(:) = NORM2(K_vectors, DIM=1)
      K_hat(:, :) = K_vectors/SPREAD(MAX(K, 1.0E-12_dp), 1, 3)
      ALLOCATE (y_K(SIZE(K_vectors, 2), MAXVAL(gaussian_lm)))
      ! (-i)^l 4π Y_lm(K̂) K^l/(2l+1)!!
      DO lm = 1, SIZE(y_K, 2)
         l = INT(SQRT(REAL(lm - 1, dp)))
         m = lm - l**2 - l - 1
         CALL y_lm(K_hat, y, l, m)
         y_K(:, lm) = (-gaussi)**l*fourpi*y*K**l/PRODUCT([(REAL(2*i + 1, dp), i=0, l)])
      END DO
      ALLOCATE (phase(SIZE(atom_positions, 2), SIZE(K_vectors, 2)))
      phase(:, :) = EXP(-gaussi*MATMUL(TRANSPOSE(atom_positions), K_vectors))
      DO c = 1, SIZE(gaussian_atom)
         g(c, :) = y_K(:, gaussian_lm(c))*EXP(-K**2/(4.0_dp*gaussian_exponent(c)))*phase(gaussian_atom(c), :)
      END DO

   END FUNCTION compensation_gaussians_fourier

! **************************************************************************************************
!> \brief Index of Γ in kpoints_DOS (the last k point at Γ), zero if there is none.
!> \param bs_env ...
!> \return ...
! **************************************************************************************************
   FUNCTION gamma_index_of_kpoints_DOS(bs_env) RESULT(i_gamma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER                                            :: i_gamma

      INTEGER                                            :: i_kp

      i_gamma = 0
      DO i_kp = 1, bs_env%kpoints_DOS%nkp
         IF (ALL(ABS(bs_env%kpoints_DOS%xkp(:, i_kp)) < 1.0E-12_dp)) i_gamma = i_kp
      END DO

   END FUNCTION gamma_index_of_kpoints_DOS

! **************************************************************************************************
!> \brief Cell of class cls of the k mesh: (i1, i2, i3) with 0 <= i < mesh, cls = 1 + i1 + mesh1 (i2
!>        + mesh2 i3).
!> \param cls ...
!> \param mesh ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION cell_of_class(cls, mesh) RESULT(cell_index)
      INTEGER, INTENT(IN)                                :: cls, mesh(3)
      INTEGER                                            :: cell_index(3)

      cell_index(1) = MODULO(cls - 1, mesh(1))
      cell_index(2) = MODULO((cls - 1)/mesh(1), mesh(2))
      cell_index(3) = (cls - 1)/(mesh(1)*mesh(2))
   END FUNCTION cell_of_class

! **************************************************************************************************
!> \brief Class of cell R modulo the k mesh.
!> \param R ...
!> \param mesh ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION class_of_cell(R, mesh) RESULT(cls)
      INTEGER, INTENT(IN)                                :: R(3), mesh(3)
      INTEGER                                            :: cls

      cls = 1 + MODULO(R(1), mesh(1)) + mesh(1)*(MODULO(R(2), mesh(2)) + mesh(2)*MODULO(R(3), &
                                                                                        mesh(3)))
   END FUNCTION class_of_cell

END MODULE gw_ri_rs_kp_sigma_x_steep_terms
