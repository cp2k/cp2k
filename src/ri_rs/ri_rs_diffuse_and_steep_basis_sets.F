!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Diffuse and steep parts of the contracted functions of all-electron basis sets,
!>        ϕ_μ = v_μ + h_μ: RI-RS represents the products of the diffuse parts v_μ on its grid, the
!>        exchange terms with a steep part h_μ are computed around the atoms
!>        (ri_rs_kp_steep_exchange.F).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_diffuse_and_steep_basis_sets
   USE ai_onecenter,                    ONLY: sg_overlap
   USE basis_set_types,                 ONLY: allocate_gto_basis_set,&
                                              copy_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type,&
                                              init_cphi_and_sphi
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: get_pseudo_inverse_diag
   USE orbital_pointers,                ONLY: nco,&
                                              nso
   USE particle_types,                  ONLY: particle_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_diffuse_and_steep_basis_sets'

   PUBLIC :: eps_pseudo_inverse, has_steep_primitives, read_separating_exponents, &
             split_ao_functions_into_diffuse_and_steep_parts

   ! eigenvalues of overlap matrices below this are left out of their pseudo-inverse (diffuse parts
   ! of the AO functions of all-electron basis sets)
   REAL(KIND=dp), PARAMETER :: eps_pseudo_inverse = 1.0E-10_dp
   ! smallest SEPARATE_CORE_VALENCE_BASIS (bohr⁻²): exp(-2αr²) = 1E-11 at 5 bohr, the end of the radial grid
   REAL(KIND=dp), PARAMETER :: min_separating_exponent = 0.5_dp

CONTAINS

! **************************************************************************************************
!> \brief Reads SEPARATE_CORE_VALENCE_BASIS: one exponent per angular momentum l = 0, 1, ...; the
!>        last value holds for all higher l
!> \param section input section with the keyword
!> \param separating_exponent value of SEPARATE_CORE_VALENCE_BASIS (bohr⁻²) for each l
! **************************************************************************************************
   SUBROUTINE read_separating_exponents(section, separating_exponent)
      TYPE(section_vals_type), POINTER                   :: section
      REAL(KIND=dp), INTENT(OUT)                         :: separating_exponent(0:)

      INTEGER                                            :: n_l
      REAL(KIND=dp), DIMENSION(:), POINTER               :: values

      CALL section_vals_val_get(section, "SEPARATE_CORE_VALENCE_BASIS", r_vals=values)
      IF (SIZE(values) == 0 .OR. ANY(values < min_separating_exponent)) THEN
         CALL cp_abort(__LOCATION__, &
                       "SEPARATE_CORE_VALENCE_BASIS needs exponents of at least 0.5 bohr^-2: steeper functions "// &
                       "are computed on a grid around their atom, more diffuse ones reach the other atoms.")
      END IF
      n_l = MIN(SIZE(values), SIZE(separating_exponent))
      separating_exponent(0:n_l - 1) = values(1:n_l)
      separating_exponent(n_l:) = values(n_l)

   END SUBROUTINE read_separating_exponents

! **************************************************************************************************
!> \brief The basis sets have a function with a steep part, h_μ /= 0 (diffuse_parts_of_set)
!> \param basis_set_AO AO basis set of each element
!> \param separating_exponent value of SEPARATE_CORE_VALENCE_BASIS (bohr⁻²) for each l
!> \return a function has a steep part
! **************************************************************************************************
   FUNCTION has_steep_primitives(basis_set_AO, separating_exponent) RESULT(has_steep)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      REAL(KIND=dp), INTENT(IN)                          :: separating_exponent(0:)
      LOGICAL                                            :: has_steep

      INTEGER                                            :: ikind, iset, n_pgf, n_shell
      LOGICAL, ALLOCATABLE                               :: is_diffuse_pgf(:)
      REAL(KIND=dp), ALLOCATABLE                         :: gcc_diffuse(:, :)

      has_steep = .FALSE.
      DO ikind = 1, SIZE(basis_set_AO)
         ASSOCIATE (basis => basis_set_AO(ikind)%gto_basis_set)
            DO iset = 1, basis%nset
               n_pgf = basis%npgf(iset)
               n_shell = basis%nshell(iset)
               CALL diffuse_parts_of_set(basis, iset, separating_exponent, is_diffuse_pgf, &
                                         gcc_diffuse)
               has_steep = ANY(gcc_diffuse /= basis%gcc(1:n_pgf, 1:n_shell, iset))
               IF (has_steep) RETURN
            END DO
         END ASSOCIATE
      END DO

   END FUNCTION has_steep_primitives

! **************************************************************************************************
!> \brief Splits every contracted function exactly into a diffuse and a steep part, ϕ_μ = v_μ + h_μ.
!>        The primitives with exponents up to SEPARATE_CORE_VALENCE_BASIS are diffuse, the others
!>        are steep (diffuse_parts_of_set).
!>        A function without steep primitives has v_μ = ϕ_μ and no steep part, a function of a set
!>        with only steep primitives has h_μ = ϕ_μ and no diffuse part. For the other functions, v_μ
!>        is a weighted least-squares fit of ϕ_μ by all diffuse primitives of the set and
!>        h_μ = ϕ_μ - v_μ. A band is then
!>
!>           ψ_n(k) = Σ_μ C_μn(k) v_μ + Σ_μ C_μn(k) h_μ
!>
!>        with the same coefficients C_μn(k). The v_μ go to basis_set_AO_valence (RI-RS grid: the
!>        exchange of the diffuse parts, in GW and RPA also χ, W and Σᶜ), the h_μ to
!>        basis_set_AO_steep (exchange terms on atom-centred grids). The indices μ of the functions
!>        with a diffuse part go to valence_aos, those with a steep part to steep_aos. Both index
!>        arrays are allocated only if the basis has steep primitives.
!> \param basis_set_AO AO basis set of each element
!> \param particle_set atoms
!> \param separating_exponent value of SEPARATE_CORE_VALENCE_BASIS (bohr⁻²) for each l
!> \param unit_nr output unit, positive on the rank that prints
!> \param basis_set_AO_valence v_μ of each element
!> \param basis_set_AO_steep h_μ of each element, not associated without steep primitives
!> \param valence_aos μ of the functions with a diffuse part
!> \param steep_aos μ of the functions with a steep part
!> \param basis_set_AO_mean ½ (ϕ_μ + v_μ) = v_μ + ½ h_μ of each element, for the products h_μ h_ν of
!>        two atoms
! **************************************************************************************************
   SUBROUTINE split_ao_functions_into_diffuse_and_steep_parts(basis_set_AO, particle_set, &
                                                              separating_exponent, unit_nr, &
                                                              basis_set_AO_valence, &
                                                              basis_set_AO_steep, valence_aos, &
                                                              steep_aos, basis_set_AO_mean)
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      TYPE(particle_type), INTENT(IN)                    :: particle_set(:)
      REAL(KIND=dp), INTENT(IN)                          :: separating_exponent(0:)
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: basis_set_AO_valence(:), &
                                                            basis_set_AO_steep(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: valence_aos(:), steep_aos(:)
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: basis_set_AO_mean(:)

      INTEGER                                            :: first_ao, first_sgf, i_ao, iatom, ikind, &
                                                            iset, ishell, kind_of_atom, last_sgf, &
                                                            n_ao, n_pgf, n_shell, nkind
      LOGICAL, ALLOCATABLE :: ao_is_steep(:), ao_is_valence(:), is_diffuse_pgf(:, :), &
         is_diffuse_pgf_of_set(:), is_diffuse_shell(:, :), is_steep_set_pgf(:, :), &
         is_steep_sgf(:), is_steep_shell(:, :), is_valence_sgf(:)
      REAL(KIND=dp), ALLOCATABLE                         :: gcc_diffuse(:, :, :), &
                                                            gcc_diffuse_of_set(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis, mean, steep, valence

      nkind = SIZE(basis_set_AO)
      ALLOCATE (basis_set_AO_valence(nkind), basis_set_AO_steep(nkind), basis_set_AO_mean(nkind))
      n_ao = 0
      DO iatom = 1, SIZE(particle_set)
         kind_of_atom = particle_set(iatom)%atomic_kind%kind_number
         n_ao = n_ao + basis_set_AO(kind_of_atom)%gto_basis_set%nsgf
      END DO
      ALLOCATE (ao_is_valence(n_ao), ao_is_steep(n_ao), SOURCE=.FALSE.)
      DO ikind = 1, nkind
         basis => basis_set_AO(ikind)%gto_basis_set
         ALLOCATE (is_diffuse_pgf(SIZE(basis%zet, 1), basis%nset), &
                   is_steep_set_pgf(SIZE(basis%zet, 1), basis%nset), &
                   is_diffuse_shell(SIZE(basis%l, 1), basis%nset), &
                   is_steep_shell(SIZE(basis%l, 1), basis%nset), SOURCE=.FALSE.)
         ALLOCATE (gcc_diffuse, SOURCE=basis%gcc)
         ALLOCATE (is_valence_sgf(basis%nsgf), is_steep_sgf(basis%nsgf), SOURCE=.FALSE.)
         DO iset = 1, basis%nset
            n_pgf = basis%npgf(iset)
            n_shell = basis%nshell(iset)
            CALL diffuse_parts_of_set(basis, iset, separating_exponent, is_diffuse_pgf_of_set, &
                                      gcc_diffuse_of_set)
            is_diffuse_pgf(1:n_pgf, iset) = is_diffuse_pgf_of_set
            gcc_diffuse(1:n_pgf, 1:n_shell, iset) = gcc_diffuse_of_set
            ! h_μ = ϕ_μ - v_μ has all primitives of its set
            is_steep_set_pgf(1:n_pgf, iset) = .NOT. ALL(is_diffuse_pgf_of_set)
            DO ishell = 1, n_shell
               is_diffuse_shell(ishell, iset) = ANY(is_diffuse_pgf_of_set)
               is_steep_shell(ishell, iset) = ANY(.NOT. is_diffuse_pgf_of_set .AND. &
                                                  basis%gcc(1:n_pgf, ishell, iset) /= 0.0_dp)
               first_sgf = basis%first_sgf(ishell, iset)
               last_sgf = basis%last_sgf(ishell, iset)
               is_valence_sgf(first_sgf:last_sgf) = is_diffuse_shell(ishell, iset)
               is_steep_sgf(first_sgf:last_sgf) = is_steep_shell(ishell, iset)
            END DO
         END DO
         IF (.NOT. ANY(is_diffuse_pgf)) THEN
            CALL cp_abort(__LOCATION__, &
                          'SEPARATE_CORE_VALENCE_BASIS: basis set '//TRIM(basis%name)// &
                          ' has no valence function.')
         END IF

         NULLIFY (valence, steep, mean)
         CALL basis_set_of_marked_functions(basis, gcc_diffuse, is_diffuse_pgf, is_diffuse_shell, &
                                            valence)
         IF (ANY(is_steep_shell)) THEN
            CALL basis_set_of_marked_functions(basis, basis%gcc - gcc_diffuse, is_steep_set_pgf, &
                                               is_steep_shell, steep)
         END IF
         basis_set_AO_valence(ikind)%gto_basis_set => valence
         basis_set_AO_steep(ikind)%gto_basis_set => steep
         CALL copy_gto_basis_set(basis, mean)
         mean%gcc(:, :, :) = 0.5_dp*(basis%gcc + gcc_diffuse)
         CALL init_cphi_and_sphi(mean, lccon=.TRUE.)
         basis_set_AO_mean(ikind)%gto_basis_set => mean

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
         DEALLOCATE (gcc_diffuse, is_diffuse_pgf, is_steep_set_pgf, is_diffuse_shell, is_steep_shell, &
                     is_valence_sgf, is_steep_sgf)
      END DO
      IF (ANY(ao_is_steep)) THEN
         ALLOCATE (valence_aos(COUNT(ao_is_valence)), steep_aos(COUNT(ao_is_steep)))
         valence_aos(:) = PACK([(i_ao, i_ao=1, n_ao)], ao_is_valence)
         steep_aos(:) = PACK([(i_ao, i_ao=1, n_ao)], ao_is_steep)
      END IF

   END SUBROUTINE split_ao_functions_into_diffuse_and_steep_parts

! **************************************************************************************************
!> \brief New basis set made of the marked contracted functions of a basis set, each with the given
!>        contraction coefficients of the marked primitives and with the norm factor norm_cgf of
!>        ϕ_μ; sets without a marked function are left out
!> \param basis basis set
!> \param gcc contraction coefficients (primitive, contracted function of the set, set)
!> \param is_kept_pgf marked primitives (primitive, set)
!> \param is_kept_shell marked contracted functions (all m of one l; index in the set, set)
!> \param part new basis set
! **************************************************************************************************
   SUBROUTINE basis_set_of_marked_functions(basis, gcc, is_kept_pgf, is_kept_shell, part)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      REAL(KIND=dp), INTENT(IN)                          :: gcc(:, :, :)
      LOGICAL, INTENT(IN)                                :: is_kept_pgf(:, :), is_kept_shell(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: part

      INTEGER                                            :: i_cgf, i_sgf, ipgf, iset, ishell, jpgf, &
                                                            jset, jshell, n_cgf, n_sgf
      INTEGER, ALLOCATABLE                               :: cgf(:), sets(:), sgf(:)
      LOGICAL, ALLOCATABLE                               :: is_kept_cgf(:), is_kept_set(:), &
                                                            is_kept_sgf(:)

      ALLOCATE (is_kept_set(basis%nset))
      is_kept_set(:) = ANY(is_kept_shell, DIM=1)
      ALLOCATE (is_kept_cgf(basis%ncgf), is_kept_sgf(basis%nsgf), SOURCE=.FALSE.)
      DO iset = 1, basis%nset
         DO ishell = 1, basis%nshell(iset)
            is_kept_cgf(basis%first_cgf(ishell, iset):basis%last_cgf(ishell, iset)) = &
               is_kept_shell(ishell, iset)
            is_kept_sgf(basis%first_sgf(ishell, iset):basis%last_sgf(ishell, iset)) = &
               is_kept_shell(ishell, iset)
         END DO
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
      part%nshell(:) = COUNT(is_kept_shell(:, sets), DIM=1)
      part%l(:, :) = 0
      part%n(:, :) = 0
      part%first_cgf(:, :) = 0
      part%last_cgf(:, :) = 0
      part%first_sgf(:, :) = 0
      part%last_sgf(:, :) = 0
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
         part%npgf(jset) = COUNT(is_kept_pgf(:, iset))
         jshell = 0
         DO ishell = 1, basis%nshell(iset)
            IF (.NOT. is_kept_shell(ishell, iset)) CYCLE
            jshell = jshell + 1
            part%l(jshell, jset) = basis%l(ishell, iset)
            part%n(jshell, jset) = basis%n(ishell, iset)
            part%gcc(1:part%npgf(jset), jshell, jset) = PACK(gcc(:, ishell, iset), &
                                                             is_kept_pgf(:, iset))
            part%first_cgf(jshell, jset) = n_cgf + 1
            part%first_sgf(jshell, jset) = n_sgf + 1
            n_cgf = n_cgf + nco(basis%l(ishell, iset))
            n_sgf = n_sgf + nso(basis%l(ishell, iset))
            part%last_cgf(jshell, jset) = n_cgf
            part%last_sgf(jshell, jset) = n_sgf
         END DO
         part%ncgf_set(jset) = n_cgf - part%first_cgf(1, jset) + 1
         part%nsgf_set(jset) = n_sgf - part%first_sgf(1, jset) + 1
         jpgf = 0
         DO ipgf = 1, basis%npgf(iset)
            IF (.NOT. is_kept_pgf(ipgf, iset)) CYCLE
            jpgf = jpgf + 1
            part%zet(jpgf, jset) = basis%zet(ipgf, iset)
            part%pgf_radius(jpgf, jset) = basis%pgf_radius(ipgf, iset)
         END DO
         part%set_radius(jset) = MAXVAL(part%pgf_radius(1:jpgf, jset))
      END DO
      part%kind_radius = MAXVAL(part%set_radius)
      part%short_kind_radius = MIN(basis%short_kind_radius, part%kind_radius)
      CALL init_cphi_and_sphi(part, lccon=.TRUE.)

   END SUBROUTINE basis_set_of_marked_functions

! **************************************************************************************************
!> \brief Diffuse primitives of a set and the diffuse parts v_μ of its functions. v_μ is the weighted
!>        least-squares fit of ϕ_μ by the diffuse primitives g_p of the set with the same l,
!>
!>           v_μ = Σ_(p diffuse) g_p T_pμ,   T_pμ = Σ_(q diffuse) [D (D S D)⁺ D]_pq ⟨g_q|r⁸|ϕ_μ⟩,
!>
!>           S_pq = ⟨g_p|r⁸|g_q⟩,   D_pq = δ_pq/√S_pp,   h_μ = ϕ_μ - v_μ,
!>
!>        where D normalises the primitives in the pseudo-inverse (...)⁺.
!>
!>        The weight r⁸ suppresses the tail of h_μ: without it h_μ has a small tail that reaches the
!>        neighbouring atoms. The primitives with an exponent up to the separating exponent of their l
!>        are diffuse (SEPARATE_CORE_VALENCE_BASIS; the smallest value of the l range for sets with
!>        several l).
!>
!>        The diffuse primitives with their contraction coefficients can be many times larger than
!>        ϕ_μ when a contraction has steep and diffuse primitives with large coefficients of
!>        opposite sign; Σˣ of a band would then be a small difference of large terms.
!> \param basis basis set
!> \param iset index of the set
!> \param separating_exponent value of SEPARATE_CORE_VALENCE_BASIS (bohr⁻²) for each l
!> \param is_diffuse_pgf diffuse primitives of the set
!> \param gcc_diffuse contraction coefficients of v_μ (primitive, contracted function of the set)
! **************************************************************************************************
   SUBROUTINE diffuse_parts_of_set(basis, iset, separating_exponent, is_diffuse_pgf, gcc_diffuse)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      INTEGER, INTENT(IN)                                :: iset
      REAL(KIND=dp), INTENT(IN)                          :: separating_exponent(0:)
      LOGICAL, ALLOCATABLE, INTENT(OUT)                  :: is_diffuse_pgf(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: gcc_diffuse(:, :)

      INTEGER                                            :: i, ipgf, ishell, l, n_diffuse, n_pgf
      INTEGER, ALLOCATABLE                               :: diffuse(:)
      REAL(KIND=dp), ALLOCATABLE                         :: norm_diffuse(:), overlap_diffuse(:, :), &
                                                            pinv_diffuse(:, :), &
                                                            weighted_overlap(:, :)

      n_pgf = basis%npgf(iset)
      ALLOCATE (is_diffuse_pgf(n_pgf), weighted_overlap(n_pgf, n_pgf))
      ALLOCATE (gcc_diffuse, SOURCE=basis%gcc(1:n_pgf, 1:basis%nshell(iset), iset))
      is_diffuse_pgf(:) = basis%zet(1:n_pgf, iset) <= &
         MINVAL(separating_exponent(basis%lmin(iset):basis%lmax(iset)))
      n_diffuse = COUNT(is_diffuse_pgf)
      ALLOCATE (norm_diffuse(n_diffuse), overlap_diffuse(n_diffuse, n_diffuse), &
                pinv_diffuse(n_diffuse, n_diffuse))
      diffuse = PACK([(ipgf, ipgf=1, n_pgf)], is_diffuse_pgf)
      DO ishell = 1, basis%nshell(iset)
         ASSOCIATE (gcc => basis%gcc(1:n_pgf, ishell, iset))
            gcc_diffuse(:, ishell) = gcc
            ! v_μ = ϕ_μ for a function without steep primitives
            IF (ALL(is_diffuse_pgf .OR. gcc == 0.0_dp)) CYCLE
            l = basis%l(ishell, iset)
            ! ⟨g_p|r⁸|g_q⟩ is the radial overlap of primitives r^l' exp(-ζ r²) with l' = l + 4
            CALL sg_overlap(weighted_overlap, l + 4, basis%zet(1:n_pgf, iset), &
                            basis%zet(1:n_pgf, iset))
            gcc_diffuse(:, ishell) = 0.0_dp
            IF (n_diffuse > 0) THEN
               ! pseudo-inverse of ⟨g_p|r⁸|g_q⟩ from the overlap of the normalised
               ! diffuse primitives
               norm_diffuse(:) = 1.0_dp/SQRT([(weighted_overlap(diffuse(i), diffuse(i)), &
                                               i=1, n_diffuse)])
               overlap_diffuse(:, :) = weighted_overlap(diffuse, diffuse)* &
                                       SPREAD(norm_diffuse, 1, n_diffuse)* &
                                       SPREAD(norm_diffuse, 2, n_diffuse)
               CALL get_pseudo_inverse_diag(overlap_diffuse, pinv_diffuse, eps_pseudo_inverse)
               pinv_diffuse(:, :) = pinv_diffuse*SPREAD(norm_diffuse, 1, n_diffuse)* &
                                    SPREAD(norm_diffuse, 2, n_diffuse)
               gcc_diffuse(diffuse, ishell) = &
                  MATMUL(pinv_diffuse, MATMUL(weighted_overlap(diffuse, :), gcc))
            END IF
         END ASSOCIATE
      END DO

   END SUBROUTINE diffuse_parts_of_set

END MODULE ri_rs_diffuse_and_steep_basis_sets
