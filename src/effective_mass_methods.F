!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Analytical k.p effective-mass reduction kernels in Hartree atomic units (hbar = 1),
!>        including two-step Kato-Rellich degenerate subspace reduction and principal-mass
!>        tensor classification.
! **************************************************************************************************
MODULE effective_mass_methods
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: diag_complex,&
                                              diamat_all
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'effective_mass_methods'

   PUBLIC :: kato_rellich_reduce, principal_masses, degenerate_range

   !> Carrier classification returned by principal_masses.
   INTEGER, PARAMETER, PUBLIC :: emass_carrier_flat = 0, &
                                 emass_carrier_electron = 1, &
                                 emass_carrier_hole = 2, &
                                 emass_carrier_saddle = 3

   !> Relative curvature threshold used by the carrier-type classification and by the
   !> zero-curvature guard of printed principal masses.
   REAL(dp), PARAMETER, PUBLIC :: carrier_tol = 1.0E-8_dp

   !> Velocity scale (a.u.) below which subspace branches are treated as unsplit along
   !> qhat to first order; it also partitions equal-velocity blocks of the two-step
   !> Kato-Rellich reduction. Symmetry-enforced extrema give ~1e-12.
   REAL(dp), PARAMETER, PRIVATE :: linear_split_tol = 1.0E-7_dp

CONTAINS

! **************************************************************************************************
!> \brief Two-step Kato-Rellich subspace reduction from precomputed nd x nd projected matrices.
!> \param aop Projected velocity operator q_a [H^(a) - E_D S^(a)]_DD
!> \param bop Second-order k.p matrix M_eff in the degenerate subspace D
!> \param sop Projected overlap derivative q_a S^(a)_DD for the moving-block Pulay shift
!> \param velocity_eigs Ascending eigenvalues of aop along q
!> \param inv_mass_eigs Directional inverse masses in 1/m_e, paired with velocity_eigs
!> \param linear_split True when the subspace splits at first order along q
! **************************************************************************************************
   SUBROUTINE kato_rellich_reduce(aop, bop, sop, velocity_eigs, inv_mass_eigs, linear_split)
      COMPLEX(dp), INTENT(IN)                            :: aop(:, :), bop(:, :), sop(:, :)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: velocity_eigs(:), inv_mass_eigs(:)
      LOGICAL, INTENT(OUT)                               :: linear_split

      COMPLEX(dp), ALLOCATABLE                           :: btilde(:, :), hblk(:, :), hvec(:, :), &
                                                            stilde(:, :), ueig(:, :)
      INTEGER                                            :: jhi, jlo, m, nd
      REAL(dp)                                           :: vbar

      linear_split = .FALSE.
      nd = SIZE(aop, 1)
      CPASSERT(nd >= 1)
      CPASSERT(ALL(SHAPE(aop) == [nd, nd]))
      CPASSERT(ALL(SHAPE(bop) == [nd, nd]))
      CPASSERT(ALL(SHAPE(sop) == [nd, nd]))

      ALLOCATE (velocity_eigs(nd), inv_mass_eigs(nd), ueig(nd, nd), btilde(nd, nd), stilde(nd, nd))
      CALL diag_complex(aop, ueig, velocity_eigs)

      btilde(:, :) = MATMUL(CONJG(TRANSPOSE(ueig)), MATMUL(bop, ueig))
      stilde(:, :) = MATMUL(CONJG(TRANSPOSE(ueig)), MATMUL(sop, ueig))
      linear_split = (velocity_eigs(nd) - velocity_eigs(1)) > linear_split_tol
      jlo = 1
      DO WHILE (jlo <= nd)
         jhi = jlo
         DO
            IF (jhi >= nd) EXIT
            IF (velocity_eigs(jhi + 1) - velocity_eigs(jhi) > linear_split_tol) EXIT
            jhi = jhi + 1
         END DO
         vbar = SUM(velocity_eigs(jlo:jhi))/REAL(jhi - jlo + 1, dp)
         m = jhi - jlo + 1
         ALLOCATE (hblk(m, m), hvec(m, m))
         hblk(:, :) = btilde(jlo:jhi, jlo:jhi) - 2.0_dp*vbar*stilde(jlo:jhi, jlo:jhi)
         CALL diag_complex(hblk, hvec, inv_mass_eigs(jlo:jhi))
         DEALLOCATE (hblk, hvec)
         jlo = jhi + 1
      END DO
   END SUBROUTINE kato_rellich_reduce

! **************************************************************************************************
!> \brief Contiguous degenerate subspace of a band on the ascending eigenvalue list.
!> \param energies Ascending generalized eigenvalues
!> \param iband Band index anchoring the subspace
!> \param eps_degeneracy Adjacent-gap criterion (Ha); gaps <= eps_degeneracy join bands
!> \param ilo Lowest band index of the subspace
!> \param ihi Highest band index of the subspace
!> \note Clustering on adjacent gaps is transitive, unlike an absolute window around
!>       energies(iband), so every member of a quasi-degenerate multiplet finds the same
!>       subspace independent of the anchor member.
! **************************************************************************************************
   SUBROUTINE degenerate_range(energies, iband, eps_degeneracy, ilo, ihi)
      REAL(dp), INTENT(IN)                               :: energies(:)
      INTEGER, INTENT(IN)                                :: iband
      REAL(dp), INTENT(IN)                               :: eps_degeneracy
      INTEGER, INTENT(OUT)                               :: ilo, ihi

      ilo = iband
      DO
         IF (ilo <= 1) EXIT
         IF (energies(ilo) - energies(ilo - 1) > eps_degeneracy) EXIT
         ilo = ilo - 1
      END DO
      ihi = iband
      DO
         IF (ihi >= SIZE(energies)) EXIT
         IF (energies(ihi + 1) - energies(ihi) > eps_degeneracy) EXIT
         ihi = ihi + 1
      END DO
   END SUBROUTINE degenerate_range

! **************************************************************************************************
!> \brief Diagonalize a 3x3 inverse mass tensor into principal masses and carrier type.
!> \param inv_mass Symmetric inverse mass tensor in 1/m_e
!> \param inv_mass_eigs Ascending principal inverse masses in 1/m_e
!> \param principal_dirs Principal directions as eigenvector columns (sign gauge arbitrary)
!> \param carrier One of emass_carrier_electron/hole/saddle/flat; semi-definite tensors of
!>        2D/1D systems (vacuum axes with vanishing inverse mass) follow the sign of the
!>        remaining nonzero components
! **************************************************************************************************
   SUBROUTINE principal_masses(inv_mass, inv_mass_eigs, principal_dirs, carrier)
      REAL(dp), INTENT(IN)                               :: inv_mass(3, 3)
      REAL(dp), INTENT(OUT)                              :: inv_mass_eigs(3), principal_dirs(3, 3)
      INTEGER, INTENT(OUT)                               :: carrier

      INTEGER                                            :: n_neg, n_pos
      REAL(dp)                                           :: a(3, 3), tol

      a = 0.5_dp*(inv_mass + TRANSPOSE(inv_mass))
      CALL diamat_all(a, inv_mass_eigs)
      principal_dirs = a
      tol = carrier_tol*MAX(1.0_dp, MAXVAL(ABS(inv_mass_eigs)))
      n_pos = COUNT(inv_mass_eigs > tol)
      n_neg = COUNT(inv_mass_eigs < -tol)
      IF (n_pos == 0 .AND. n_neg == 0) THEN
         carrier = emass_carrier_flat
      ELSE IF (n_pos > 0 .AND. n_neg == 0) THEN
         carrier = emass_carrier_electron
      ELSE IF (n_neg > 0 .AND. n_pos == 0) THEN
         carrier = emass_carrier_hole
      ELSE
         carrier = emass_carrier_saddle
      END IF
   END SUBROUTINE principal_masses

END MODULE effective_mass_methods
