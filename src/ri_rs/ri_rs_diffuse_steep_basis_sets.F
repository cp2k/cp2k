!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Diffuse and steep parts of the contracted functions of all-electron basis sets,
!>        ϕ_μ = v_μ + h_μ: RI-RS represents the products of the diffuse parts v_μ on its grid, the
!>        products with a steep part h_μ are fitted around the atoms (ri_rs_steep_products.F).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_diffuse_steep_basis_sets
   USE ai_onecenter,                    ONLY: sg_overlap
   USE basis_set_types,                 ONLY: allocate_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type,&
                                              init_cphi_and_sphi
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: get_pseudo_inverse_diag
   USE particle_types,                  ONLY: particle_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_diffuse_steep_basis_sets'

   PUBLIC :: eps_pseudo_inverse, has_steep_primitives, read_separating_exponents, &
             split_ao_functions_into_diffuse_and_steep_parts

   ! eigenvalues of overlap matrices below this are left out of their pseudo-inverse (all-electron GW,
   ! diffuse parts of the AO functions)
   REAL(KIND=dp), PARAMETER :: eps_pseudo_inverse = 1.0E-10_dp

CONTAINS

! **************************************************************************************************
!> \brief Reads SEPARATE_CORE_VALENCE_BASIS: one exponent per angular momentum l = 0, 1, ...; the
!>        last value holds for all higher l
!> \param section input section with the keyword
!> \param separating_exponent largest exponent (bohr⁻²) of a diffuse primitive for each l
! **************************************************************************************************
   SUBROUTINE read_separating_exponents(section, separating_exponent)
      TYPE(section_vals_type), POINTER                   :: section
      REAL(KIND=dp), INTENT(OUT)                         :: separating_exponent(0:)

      INTEGER                                            :: n_l
      REAL(KIND=dp), DIMENSION(:), POINTER               :: values

      CALL section_vals_val_get(section, "SEPARATE_CORE_VALENCE_BASIS", r_vals=values)
      IF (SIZE(values) == 0 .OR. ANY(values <= 0.0_dp)) THEN
         CPABORT("SEPARATE_CORE_VALENCE_BASIS needs positive exponents")
      END IF
      n_l = MIN(SIZE(values), SIZE(separating_exponent))
      separating_exponent(0:n_l - 1) = values(1:n_l)
      separating_exponent(n_l:) = values(n_l)

   END SUBROUTINE read_separating_exponents

! **************************************************************************************************
!> \brief A basis set has a primitive with an exponent above the separating exponent of its l
!> \param basis_set_AO AO basis set of each element
!> \param separating_exponent largest exponent (bohr⁻²) of a diffuse primitive for each l
!> \return ...
! **************************************************************************************************
   FUNCTION has_steep_primitives(basis_set_AO, separating_exponent) RESULT(has_steep)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      REAL(KIND=dp), INTENT(IN)                          :: separating_exponent(0:)
      LOGICAL                                            :: has_steep

      INTEGER                                            :: ikind, iset

      has_steep = .FALSE.
      DO ikind = 1, SIZE(basis_set_AO)
         ASSOCIATE (basis => basis_set_AO(ikind)%gto_basis_set)
            DO iset = 1, basis%nset
               has_steep = has_steep .OR. &
                           ANY(basis%zet(1:basis%npgf(iset), iset) > &
                               MINVAL(separating_exponent(basis%lmin(iset):basis%lmax(iset))))
            END DO
         END ASSOCIATE
      END DO

   END FUNCTION has_steep_primitives

! **************************************************************************************************
!> \brief Splits every contracted function exactly into a diffuse and a steep part, ϕ_μ = v_μ + h_μ.
!>        A primitive g_p is steep when its exponent is above the separating exponent of its angular
!>        momentum (SEPARATE_CORE_VALENCE_BASIS; the smallest value of the l range for sets with
!>        several l). In a set with only diffuse (only
!>        steep) primitives, v_μ = ϕ_μ (h_μ = ϕ_μ). In a set with both, v_μ is a weighted least-squares
!>        fit of ϕ_μ by all diffuse primitives of the set and h_μ = ϕ_μ - v_μ
!>        (fit_diffuse_parts_of_mixed_sets). A band is then
!>
!>           ψ_n(k) = Σ_μ C_μn(k) v_μ + Σ_μ C_μn(k) h_μ
!>
!>        with the same coefficients C_μn(k). The v_μ go to basis_set_AO_valence, the h_μ to
!>        basis_set_AO_steep. The indices μ of the functions
!>        with a diffuse part go to valence_aos, those with a steep part to steep_aos; a function
!>        with only diffuse (only steep) primitives has no steep (no diffuse) part. Both index
!>        arrays are allocated only if the basis has steep primitives.
!> \param basis_set_AO AO basis set of each element
!> \param particle_set atoms
!> \param separating_exponent largest exponent (bohr⁻²) of a diffuse primitive for each l
!> \param unit_nr output unit, positive on the rank that prints
!> \param basis_set_AO_valence v_μ of each element
!> \param basis_set_AO_steep h_μ of each element, not associated without steep primitives
!> \param valence_aos μ of the functions with a diffuse part
!> \param steep_aos μ of the functions with a steep part
! **************************************************************************************************
   SUBROUTINE split_ao_functions_into_diffuse_and_steep_parts(basis_set_AO, particle_set, &
                                                              separating_exponent, unit_nr, &
                                                              basis_set_AO_valence, &
                                                              basis_set_AO_steep, valence_aos, &
                                                              steep_aos)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      TYPE(particle_type), INTENT(IN)                    :: particle_set(:)
      REAL(KIND=dp), INTENT(IN)                          :: separating_exponent(0:)
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: basis_set_AO_valence(:), &
                                                            basis_set_AO_steep(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: valence_aos(:), steep_aos(:)

      INTEGER                                            :: first_ao, first_sgf, i_ao, iatom, ikind, &
                                                            iset, kind_of_atom, last_sgf, n_ao, &
                                                            n_pgf, nkind
      LOGICAL, ALLOCATABLE :: ao_is_steep(:), ao_is_valence(:), is_diffuse_pgf(:, :), &
         is_steep_pgf(:, :), is_steep_set_pgf(:, :), is_steep_sgf(:), is_valence_sgf(:)
      REAL(KIND=dp)                                      :: threshold
      TYPE(gto_basis_set_type), POINTER                  :: basis, steep, valence

      nkind = SIZE(basis_set_AO)
      ALLOCATE (basis_set_AO_valence(nkind), basis_set_AO_steep(nkind))
      n_ao = 0
      DO iatom = 1, SIZE(particle_set)
         kind_of_atom = particle_set(iatom)%atomic_kind%kind_number
         n_ao = n_ao + basis_set_AO(kind_of_atom)%gto_basis_set%nsgf
      END DO
      ALLOCATE (ao_is_valence(n_ao), ao_is_steep(n_ao), SOURCE=.FALSE.)
      DO ikind = 1, nkind
         basis => basis_set_AO(ikind)%gto_basis_set
         ALLOCATE (is_diffuse_pgf(SIZE(basis%zet, 1), basis%nset), &
                   is_steep_pgf(SIZE(basis%zet, 1), basis%nset), &
                   is_steep_set_pgf(SIZE(basis%zet, 1), basis%nset), SOURCE=.FALSE.)
         ALLOCATE (is_valence_sgf(basis%nsgf), is_steep_sgf(basis%nsgf), SOURCE=.FALSE.)
         DO iset = 1, basis%nset
            threshold = MINVAL(separating_exponent(basis%lmin(iset):basis%lmax(iset)))
            n_pgf = basis%npgf(iset)
            is_diffuse_pgf(1:n_pgf, iset) = basis%zet(1:n_pgf, iset) <= threshold
            is_steep_pgf(1:n_pgf, iset) = basis%zet(1:n_pgf, iset) > threshold
            ! h_μ = ϕ_μ - v_μ has all primitives of its set
            is_steep_set_pgf(1:n_pgf, iset) = ANY(is_steep_pgf(:, iset))
            first_sgf = basis%first_sgf(1, iset)
            last_sgf = basis%last_sgf(basis%nshell(iset), iset)
            is_valence_sgf(first_sgf:last_sgf) = ANY(is_diffuse_pgf(:, iset))
            is_steep_sgf(first_sgf:last_sgf) = ANY(is_steep_pgf(:, iset))
         END DO
         IF (.NOT. ANY(is_diffuse_pgf)) THEN
            CALL cp_abort(__LOCATION__, &
                          'SEPARATE_CORE_VALENCE_BASIS: basis set '//TRIM(basis%name)// &
                          ' has no valence function.')
         END IF

         NULLIFY (valence, steep)
         CALL basis_set_of_marked_primitives(basis, is_diffuse_pgf, valence)
         IF (ANY(is_steep_pgf)) THEN
            CALL basis_set_of_marked_primitives(basis, is_steep_set_pgf, steep)
            CALL fit_diffuse_parts_of_mixed_sets(basis, is_diffuse_pgf, is_steep_pgf, valence, steep)
            CALL init_cphi_and_sphi(steep, lccon=.TRUE.)
         END IF
         CALL init_cphi_and_sphi(valence, lccon=.TRUE.)
         basis_set_AO_valence(ikind)%gto_basis_set => valence
         basis_set_AO_steep(ikind)%gto_basis_set => steep

         first_ao = 1
         DO iatom = 1, SIZE(particle_set)
            kind_of_atom = particle_set(iatom)%atomic_kind%kind_number
            IF (kind_of_atom == ikind) THEN
               ao_is_valence(first_ao:first_ao + basis%nsgf - 1) = is_valence_sgf
               ao_is_steep(first_ao:first_ao + basis%nsgf - 1) = is_steep_sgf
            END IF
            first_ao = first_ao + basis_set_AO(kind_of_atom)%gto_basis_set%nsgf
         END DO

         IF (unit_nr > 0) THEN
            WRITE (unit_nr, '(T2,A,T61,2I10)') 'Steep and diffuse parts of functions of '// &
               TRIM(basis%name), COUNT(is_steep_sgf), COUNT(is_valence_sgf)
         END IF
         DEALLOCATE (is_diffuse_pgf, is_steep_pgf, is_steep_set_pgf, is_valence_sgf, is_steep_sgf)
      END DO
      IF (ANY(ao_is_steep)) THEN
         ALLOCATE (valence_aos(COUNT(ao_is_valence)), steep_aos(COUNT(ao_is_steep)))
         valence_aos(:) = PACK([(i_ao, i_ao=1, n_ao)], ao_is_valence)
         steep_aos(:) = PACK([(i_ao, i_ao=1, n_ao)], ao_is_steep)
      END IF

   END SUBROUTINE split_ao_functions_into_diffuse_and_steep_parts

! **************************************************************************************************
!> \brief New basis set made of the marked primitives of a basis set: each contracted function
!>        keeps the contraction coefficients of its marked primitives; sets without a marked
!>        primitive are left out. cphi, sphi, scon and ccon are set by init_cphi_and_sphi once the
!>        contraction coefficients are final.
!> \param basis ...
!> \param is_kept_pgf marked primitives (primitive, set)
!> \param part new basis set
! **************************************************************************************************
   SUBROUTINE basis_set_of_marked_primitives(basis, is_kept_pgf, part)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      LOGICAL, INTENT(IN)                                :: is_kept_pgf(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: part

      INTEGER                                            :: first_cgf, first_sgf, i_cgf, i_sgf, &
                                                            ipgf, iset, jpgf, jset, last_cgf, &
                                                            last_sgf, n_cgf, n_sgf
      INTEGER, ALLOCATABLE                               :: cgf(:), sets(:), sgf(:)
      LOGICAL, ALLOCATABLE                               :: is_kept_cgf(:), is_kept_set(:), &
                                                            is_kept_sgf(:)

      ALLOCATE (is_kept_set(basis%nset))
      is_kept_set(:) = ANY(is_kept_pgf, DIM=1)
      ALLOCATE (is_kept_cgf(basis%ncgf), is_kept_sgf(basis%nsgf), SOURCE=.FALSE.)
      DO iset = 1, basis%nset
         IF (.NOT. is_kept_set(iset)) CYCLE
         is_kept_cgf(basis%first_cgf(1, iset):basis%last_cgf(basis%nshell(iset), iset)) = .TRUE.
         is_kept_sgf(basis%first_sgf(1, iset):basis%last_sgf(basis%nshell(iset), iset)) = .TRUE.
      END DO
      ALLOCATE (sets(COUNT(is_kept_set)), cgf(COUNT(is_kept_cgf)), sgf(COUNT(is_kept_sgf)))
      sets(:) = PACK([(iset, iset=1, basis%nset)], is_kept_set)
      cgf(:) = PACK([(i_cgf, i_cgf=1, basis%ncgf)], is_kept_cgf)
      sgf(:) = PACK([(i_sgf, i_sgf=1, basis%nsgf)], is_kept_sgf)
      CALL allocate_gto_basis_set(part)
      part%name = basis%name
      part%aliases = basis%aliases
      part%norm_type = basis%norm_type
      part%nset = SIZE(sets)
      part%ncgf = SIZE(cgf)
      part%nsgf = SIZE(sgf)
      ALLOCATE (part%cgf_symbol(part%ncgf), part%norm_cgf(part%ncgf), part%lx(part%ncgf), &
                part%ly(part%ncgf), part%lz(part%ncgf))
      ALLOCATE (part%sgf_symbol(part%nsgf), part%m(part%nsgf))
      ALLOCATE (part%set_radius(part%nset), part%lmax(part%nset), part%lmin(part%nset), &
                part%ncgf_set(part%nset), part%npgf(part%nset), part%nsgf_set(part%nset), &
                part%nshell(part%nset))
      ALLOCATE (part%cphi(SIZE(basis%cphi, 1), part%ncgf), &
                part%ccon(SIZE(basis%cphi, 1), part%ncgf), &
                part%sphi(SIZE(basis%sphi, 1), part%nsgf), &
                part%scon(SIZE(basis%scon, 1), part%nsgf))
      ALLOCATE (part%pgf_radius(SIZE(basis%pgf_radius, 1), part%nset), &
                part%zet(SIZE(basis%zet, 1), part%nset), part%l(SIZE(basis%l, 1), part%nset), &
                part%n(SIZE(basis%n, 1), part%nset), &
                part%gcc(SIZE(basis%gcc, 1), SIZE(basis%gcc, 2), part%nset), &
                part%first_cgf(SIZE(basis%first_cgf, 1), part%nset), &
                part%last_cgf(SIZE(basis%last_cgf, 1), part%nset), &
                part%first_sgf(SIZE(basis%first_sgf, 1), part%nset), &
                part%last_sgf(SIZE(basis%last_sgf, 1), part%nset))
      part%cgf_symbol(:) = basis%cgf_symbol(cgf)
      part%norm_cgf(:) = basis%norm_cgf(cgf)
      part%lx(:) = basis%lx(cgf)
      part%ly(:) = basis%ly(cgf)
      part%lz(:) = basis%lz(cgf)
      part%sgf_symbol(:) = basis%sgf_symbol(sgf)
      part%m(:) = basis%m(sgf)
      part%lmax(:) = basis%lmax(sets)
      part%lmin(:) = basis%lmin(sets)
      part%ncgf_set(:) = basis%ncgf_set(sets)
      part%nsgf_set(:) = basis%nsgf_set(sets)
      part%nshell(:) = basis%nshell(sets)
      part%l(:, :) = basis%l(:, sets)
      part%n(:, :) = basis%n(:, sets)
      part%pgf_radius(:, :) = 0.0_dp
      part%zet(:, :) = 0.0_dp
      part%gcc(:, :, :) = 0.0_dp
      part%cphi(:, :) = 0.0_dp
      part%ccon(:, :) = 0.0_dp
      part%sphi(:, :) = 0.0_dp
      part%scon(:, :) = 0.0_dp
      ! indices of the contracted and spherical functions, counted within the new basis set
      n_cgf = 0
      n_sgf = 0
      DO jset = 1, SIZE(sets)
         iset = sets(jset)
         first_cgf = basis%first_cgf(1, iset)
         last_cgf = basis%last_cgf(basis%nshell(iset), iset)
         first_sgf = basis%first_sgf(1, iset)
         last_sgf = basis%last_sgf(basis%nshell(iset), iset)
         part%first_cgf(:, jset) = basis%first_cgf(:, iset) - first_cgf + n_cgf + 1
         part%last_cgf(:, jset) = basis%last_cgf(:, iset) - first_cgf + n_cgf + 1
         part%first_sgf(:, jset) = basis%first_sgf(:, iset) - first_sgf + n_sgf + 1
         part%last_sgf(:, jset) = basis%last_sgf(:, iset) - first_sgf + n_sgf + 1
         jpgf = 0
         DO ipgf = 1, basis%npgf(iset)
            IF (.NOT. is_kept_pgf(ipgf, iset)) CYCLE
            jpgf = jpgf + 1
            part%zet(jpgf, jset) = basis%zet(ipgf, iset)
            part%pgf_radius(jpgf, jset) = basis%pgf_radius(ipgf, iset)
            part%gcc(jpgf, :, jset) = basis%gcc(ipgf, :, iset)
         END DO
         part%npgf(jset) = jpgf
         part%set_radius(jset) = MAXVAL(part%pgf_radius(1:jpgf, jset))
         n_cgf = n_cgf + last_cgf - first_cgf + 1
         n_sgf = n_sgf + last_sgf - first_sgf + 1
      END DO
      part%kind_radius = MAXVAL(part%set_radius)
      part%short_kind_radius = MIN(basis%short_kind_radius, part%kind_radius)

   END SUBROUTINE basis_set_of_marked_primitives

! **************************************************************************************************
!> \brief Diffuse and steep parts of the contracted functions of the sets with diffuse and steep
!>        primitives. v_μ is the weighted least-squares fit of ϕ_μ by the diffuse primitives g_p of
!>        the set with the same l,
!>
!>           v_μ = Σ_(p diffuse) g_p T_pμ,   T_pμ = Σ_(q diffuse) [D (D S D)⁺ D]_pq ⟨g_q|r⁸|ϕ_μ⟩,
!>
!>           S_pq = ⟨g_p|r⁸|g_q⟩,   D_pq = δ_pq/√S_pp  (normalised primitives in the pseudo-inverse),
!>
!>           h_μ = ϕ_μ - v_μ.
!>
!>        The weight r⁸ suppresses the tail of h_μ; without it h_μ has a small tail that reaches the
!>        neighbouring atoms. All-electron GW needs this because its Σˣ leaves out the products of the
!>        h_μ of two different atoms. RI-RS Hartree-Fock at the Γ point has these products; there the
!>        weight keeps the number of atoms near a steep part small.
!>
!>        The diffuse primitives with their contraction coefficients
!>        themselves can be many times larger than ϕ_μ when a contraction has steep and diffuse
!>        primitives with large coefficients of opposite sign; Σˣ of a band would then be a small
!>        difference of large terms.
!> \param basis ...
!> \param is_diffuse_pgf diffuse primitives (primitive, set)
!> \param is_steep_pgf steep primitives (primitive, set)
!> \param valence on input the diffuse primitives with the contraction coefficients of ϕ_μ
!>        (basis_set_of_marked_primitives), on output the v_μ
!> \param steep on input ϕ_μ of the sets with a steep primitive (basis_set_of_marked_primitives of all
!>        their primitives), on output the h_μ
! **************************************************************************************************
   SUBROUTINE fit_diffuse_parts_of_mixed_sets(basis, is_diffuse_pgf, is_steep_pgf, valence, steep)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      LOGICAL, INTENT(IN)                                :: is_diffuse_pgf(:, :), is_steep_pgf(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: valence, steep

      INTEGER                                            :: i, ipgf, iset, l, n_diffuse, n_pgf, &
                                                            n_shell, set_h, set_v
      INTEGER, ALLOCATABLE                               :: diffuse(:), shells(:)
      REAL(KIND=dp), ALLOCATABLE                         :: norm_diffuse(:), overlap_diffuse(:, :), &
                                                            overlap_pgf(:, :), pinv_diffuse(:, :)

      set_v = 0
      set_h = 0
      DO iset = 1, basis%nset
         IF (ANY(is_diffuse_pgf(:, iset))) set_v = set_v + 1
         IF (ANY(is_steep_pgf(:, iset))) set_h = set_h + 1
         IF (.NOT. (ANY(is_diffuse_pgf(:, iset)) .AND. ANY(is_steep_pgf(:, iset)))) CYCLE
         n_pgf = basis%npgf(iset)
         n_diffuse = COUNT(is_diffuse_pgf(1:n_pgf, iset))
         ALLOCATE (diffuse(n_diffuse), norm_diffuse(n_diffuse))
         diffuse(:) = PACK([(ipgf, ipgf=1, n_pgf)], is_diffuse_pgf(1:n_pgf, iset))
         DO l = basis%lmin(iset), basis%lmax(iset)
            n_shell = COUNT(basis%l(1:basis%nshell(iset), iset) == l)
            IF (n_shell == 0) CYCLE
            ALLOCATE (shells(n_shell), overlap_pgf(n_pgf, n_pgf), &
                      overlap_diffuse(n_diffuse, n_diffuse), pinv_diffuse(n_diffuse, n_diffuse))
            shells(:) = PACK([(i, i=1, basis%nshell(iset))], basis%l(1:basis%nshell(iset), iset) == l)
            ! ⟨g_p|r⁸|g_q⟩ is the radial overlap of primitives r^l' exp(-ζ r²) with l' = l + 4
            CALL sg_overlap(overlap_pgf, l + 4, basis%zet(1:n_pgf, iset), basis%zet(1:n_pgf, iset))
            ! pseudo-inverse of ⟨g_p|r⁸|g_q⟩ from the overlap of the normalised diffuse primitives
            norm_diffuse(:) = 1.0_dp/SQRT([(overlap_pgf(diffuse(i), diffuse(i)), i=1, n_diffuse)])
            overlap_diffuse(:, :) = overlap_pgf(diffuse, diffuse)* &
                                    SPREAD(norm_diffuse, 1, n_diffuse)* &
                                    SPREAD(norm_diffuse, 2, n_diffuse)
            CALL get_pseudo_inverse_diag(overlap_diffuse, pinv_diffuse, eps_pseudo_inverse)
            pinv_diffuse(:, :) = pinv_diffuse*SPREAD(norm_diffuse, 1, n_diffuse)* &
                                 SPREAD(norm_diffuse, 2, n_diffuse)

            ! v_μ = Σ_p g_p T_pμ, h_μ = ϕ_μ - v_μ (the rows of the diffuse primitives change); v_μ and
            ! h_μ keep the norm factor norm_cgf of ϕ_μ
            valence%gcc(1:n_diffuse, shells, set_v) = &
               MATMUL(pinv_diffuse, MATMUL(overlap_pgf(diffuse, :), basis%gcc(1:n_pgf, shells, iset)))
            steep%gcc(diffuse, shells, set_h) = steep%gcc(diffuse, shells, set_h) - &
                                                valence%gcc(1:n_diffuse, shells, set_v)
            DEALLOCATE (shells, overlap_pgf, overlap_diffuse, pinv_diffuse)
         END DO
         DEALLOCATE (diffuse, norm_diffuse)
      END DO

   END SUBROUTINE fit_diffuse_parts_of_mixed_sets

END MODULE ri_rs_diffuse_steep_basis_sets
