!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Derivatives of the two-centre integrals of the RI basis functions, for the forces and the
!>        stress of RI-RS with and without k-points
! **************************************************************************************************
MODULE ri_rs_two_centre_derivatives
   USE ai_contraction,                  ONLY: ab_contract
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE coulomb_integral_interface,      ONLY: compute_coulomb_2c_derivs,&
                                              coulomb_integral_context_type
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE orbital_pointers,                ONLY: ncoset
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_two_centre_derivatives'

   PUBLIC :: two_centre_derivative_of_atom_pair

CONTAINS

! **************************************************************************************************
!> \brief Derivative of the two-centre integrals of the RI basis functions P of an atom A and Q of
!>        an atom B with respect to the position of A (minus that with respect to B),
!>
!>          Σ_PQ Γ_PQ d(P|v|Q)/dR_A
!> \param basis_a RI basis of A
!> \param basis_b RI basis of B
!> \param ra position of A
!> \param rb position of B
!> \param dr_ab range of v in the screening of the basis function sets
!> \param v_operator interaction v
!> \param context initialized for first derivatives of v
!> \param gamma_ab Γ_PQ
!> \param term the derivative
! **************************************************************************************************
   SUBROUTINE two_centre_derivative_of_atom_pair(basis_a, basis_b, ra, rb, dr_ab, v_operator, &
                                                 context, gamma_ab, term)
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      REAL(KIND=dp), INTENT(IN)                          :: ra(3), rb(3), dr_ab
      TYPE(coulomb_operator_type), INTENT(IN)            :: v_operator
      TYPE(coulomb_integral_context_type), INTENT(INOUT) :: context
      REAL(KIND=dp), INTENT(IN)                          :: gamma_ab(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: term(3)

      INTEGER                                            :: i_xyz, iset, jset, ncoi, ncoj, nsgfi, &
                                                            nsgfj, sgfi, sgfj
      REAL(KIND=dp)                                      :: dab
      REAL(KIND=dp), ALLOCATABLE                         :: contracted(:, :), derivatives(:, :, :)

      term(:) = 0.0_dp
      dab = NORM2(rb - ra)
      DO iset = 1, basis_a%nset
         ncoi = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset))
         sgfi = basis_a%first_sgf(1, iset)
         nsgfi = basis_a%nsgf_set(iset)
         DO jset = 1, basis_b%nset
            IF (basis_a%set_radius(iset) + basis_b%set_radius(jset) + dr_ab < dab) CYCLE
            ncoj = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset))
            sgfj = basis_b%first_sgf(1, jset)
            nsgfj = basis_b%nsgf_set(jset)
            ALLOCATE (derivatives(ncoi, ncoj, 3), contracted(nsgfi, nsgfj))
            derivatives = 0.0_dp
            CALL compute_coulomb_2c_derivs(derivatives, basis_a%lmin(iset), basis_a%lmax(iset), &
                                           basis_a%npgf(iset), basis_a%zet(:, iset), &
                                           basis_a%pgf_radius(:, iset), ra, basis_b%lmin(jset), &
                                           basis_b%lmax(jset), basis_b%npgf(jset), &
                                           basis_b%zet(:, jset), basis_b%pgf_radius(:, jset), rb, &
                                           dab, context, v_operator)
            DO i_xyz = 1, 3
               contracted = 0.0_dp
               CALL ab_contract(contracted, derivatives(:, :, i_xyz), basis_a%sphi(:, sgfi:), &
                                basis_b%sphi(:, sgfj:), ncoi, ncoj, nsgfi, nsgfj)
               term(i_xyz) = term(i_xyz) + &
                             SUM(contracted*gamma_ab(sgfi:sgfi + nsgfi - 1, sgfj:sgfj + nsgfj - 1))
            END DO
            DEALLOCATE (derivatives, contracted)
         END DO
      END DO

   END SUBROUTINE two_centre_derivative_of_atom_pair

END MODULE ri_rs_two_centre_derivatives
