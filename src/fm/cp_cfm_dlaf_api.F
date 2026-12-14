!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE cp_cfm_dlaf_api

   USE cp_cfm_basic_linalg, ONLY: cp_cfm_uplo_to_full
   USE cp_cfm_types, ONLY: cp_cfm_type
#if defined(__DLAF)
   USE cp_dlaf_utils_api, ONLY: cp_dlaf_create_grid
   USE dlaf_fortran, ONLY: dlaf_pzheevd, &
                           dlaf_pzheevd_partial_spectrum, &
                           dlaf_pzhegvd, &
                           dlaf_pzhegvd_partial_spectrum, &
                           dlaf_pzpotrf, &
                           dlaf_pzpotri
#endif
   USE kinds, ONLY: dp, int_8
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'cp_cfm_dlaf_api'

   PUBLIC :: cp_cfm_pzpotrf_dlaf, cp_cfm_pzpotri_dlaf
   PUBLIC :: cp_cfm_diag_dlaf, cp_cfm_diag_gen_dlaf

CONTAINS

!***************************************************************************************************
!> \brief Cholesky factorization using DLA-Future
!> \param uplo ...
!> \param n Matrix size
!> \param a Local matrix
!> \param ia Row index of first row (has to be 1)
!> \param ja Col index of first column (has to be 1)
!> \param desca ScaLAPACK matrix descriptor
!> \param info 0 if factorization completed normally
!> \author Rocco Meli
! **************************************************************************************************
   SUBROUTINE cp_cfm_pzpotrf_dlaf(uplo, n, a, ia, ja, desca, info)
      CHARACTER, INTENT(IN)                              :: uplo
      INTEGER, INTENT(IN)                                :: n
      COMPLEX(KIND=dp), DIMENSION(:, :), TARGET          :: a
      INTEGER, INTENT(IN)                                :: ia, ja
      INTEGER, DIMENSION(9)                              :: desca
      INTEGER, TARGET                                    :: info

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_pzpotrf_dlaf'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)
#if defined(__DLAF)
      CALL dlaf_pzpotrf(uplo, n, a, ia, ja, desca, info)
#else
      MARK_USED(uplo)
      MARK_USED(n)
      MARK_USED(a)
      MARK_USED(ia)
      MARK_USED(ja)
      MARK_USED(desca)
      MARK_USED(info)
      CPABORT("CP2K compiled without the DLA-Future library.")
#endif
      CALL timestop(handle)
   END SUBROUTINE cp_cfm_pzpotrf_dlaf

!***************************************************************************************************
!> \brief Inverse from Cholesky factorization using DLA-Future
!> \param uplo ...
!> \param n Matrix size
!> \param a Local matrix
!> \param ia Row index of first row (has to be 1)
!> \param ja Col index of first column (has to be 1)
!> \param desca ScaLAPACK matrix descriptor
!> \param info 0 if factorization completed normally
!> \author Rocco Meli
! **************************************************************************************************
   SUBROUTINE cp_cfm_pzpotri_dlaf(uplo, n, a, ia, ja, desca, info)
      CHARACTER, INTENT(IN)                              :: uplo
      INTEGER, INTENT(IN)                                :: n
      COMPLEX(KIND=dp), DIMENSION(:, :), TARGET          :: a
      INTEGER, INTENT(IN)                                :: ia, ja
      INTEGER, DIMENSION(9)                              :: desca
      INTEGER, TARGET                                    :: info

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_pzpotri_dlaf'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)
#if defined(__DLAF)
      CALL dlaf_pzpotri(uplo, n, a, ia, ja, desca, info)
#else
      MARK_USED(uplo)
      MARK_USED(n)
      MARK_USED(a)
      MARK_USED(ia)
      MARK_USED(ja)
      MARK_USED(desca)
      MARK_USED(info)
      CPABORT("CP2K compiled without the DLA-Future library.")
#endif
      CALL timestop(handle)
   END SUBROUTINE cp_cfm_pzpotri_dlaf

! **************************************************************************************************
!> \brief DLA-Future eigensolver for complex Hermitian matrices
!> \param matrix ...
!> \param eigenvectors ...
!> \param eigenvalues ...
!> \author Rocco Meli
! **************************************************************************************************
   SUBROUTINE cp_cfm_diag_dlaf(matrix, eigenvectors, eigenvalues)

      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_diag_dlaf'

      INTEGER                                            :: handle, n, nmo
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), TARGET   :: eig

      CALL timeset(routineN, handle)

      n = matrix%matrix_struct%nrow_global
      nmo = SIZE(eigenvalues, 1)

      ! DLA-Future always writes all n eigenpairs; il/iu only limits the back-transformation.
      ! Both w and z must therefore be full n-sized regardless of nmo.
      ALLOCATE (eig(n))
      IF (nmo < n .AND. eigenvectors%matrix_struct%ncol_global == n) THEN
         CALL cp_cfm_diag_dlaf_base(matrix, eigenvectors, eig, &
                                    il=1_int_8, iu=INT(nmo, int_8))
         eigenvalues(1:nmo) = eig(1:nmo)
      ELSE
         CALL cp_cfm_diag_dlaf_base(matrix, eigenvectors, eig)
         eigenvalues(1:MIN(nmo, n)) = eig(1:MIN(nmo, n))
      END IF
      DEALLOCATE (eig)

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_diag_dlaf

! **************************************************************************************************
!> \brief DLA-Future generalized eigensolver for complex Hermitian matrices
!> \param amatrix ...
!> \param bmatrix ...
!> \param eigenvectors ...
!> \param eigenvalues ...
!> \author Rocco Meli
! **************************************************************************************************
   SUBROUTINE cp_cfm_diag_gen_dlaf(amatrix, bmatrix, eigenvectors, eigenvalues)

      TYPE(cp_cfm_type), INTENT(IN)                      :: amatrix, bmatrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_diag_gen_dlaf'

      INTEGER                                            :: handle, n, nmo
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), TARGET   :: eig

      CALL timeset(routineN, handle)

      n = amatrix%matrix_struct%nrow_global
      nmo = SIZE(eigenvalues, 1)

      ! DLA-Future always writes all n eigenpairs; il/iu only limits the back-transformation.
      ! Both w and z must therefore be full n-sized regardless of nmo.
      ALLOCATE (eig(n))
      IF (nmo < n .AND. eigenvectors%matrix_struct%ncol_global == n) THEN
         CALL cp_cfm_diag_gen_dlaf_base(amatrix, bmatrix, eigenvectors, eig, &
                                        il=1_int_8, iu=INT(nmo, int_8))
         eigenvalues(1:nmo) = eig(1:nmo)
      ELSE
         CALL cp_cfm_diag_gen_dlaf_base(amatrix, bmatrix, eigenvectors, eig)
         eigenvalues(1:MIN(nmo, n)) = eig(1:MIN(nmo, n))
      END IF
      DEALLOCATE (eig)

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_diag_gen_dlaf

   !***************************************************************************************************
!> \brief DLA-Future standard eigensolver for complex Hermitian matrices
!> \param matrix ...
!> \param eigenvectors ...
!> \param eigenvalues ...
!> \param il 1-based index of the smallest eigenvalue to compute (optional, for partial spectrum)
!> \param iu 1-based index of the largest eigenvalue to compute (optional, for partial spectrum)
!> \author Rocco Meli
! **************************************************************************************************
   SUBROUTINE cp_cfm_diag_dlaf_base(matrix, eigenvectors, eigenvalues, il, iu)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT), TARGET   :: eigenvalues
      INTEGER(KIND=int_8), INTENT(IN), OPTIONAL          :: il, iu

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_diag_dlaf_base'
      CHARACTER, PARAMETER                               :: uplo = 'L'

      CHARACTER(LEN=100)                                 :: message
      CHARACTER(LEN=25)                                  :: dlaf_name
      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, z
      INTEGER                                            :: blacs_context, dlaf_handle, handle, n
      INTEGER, DIMENSION(9)                              :: desca, descz
      INTEGER, TARGET                                    :: info

      CALL timeset(routineN, handle)

#if defined(__DLAF)
      ! DLAF needs the lower triangular part
      ! Use eigenvectors matrix as workspace
      CALL cp_cfm_uplo_to_full(matrix, eigenvectors)

      ! Create DLAF grid from BLACS context (if already present, does nothing)
      blacs_context = matrix%matrix_struct%context%get_handle()
      CALL cp_dlaf_create_grid(blacs_context)

      n = matrix%matrix_struct%nrow_global

      a => matrix%local_data
      z => eigenvectors%local_data

      desca(:) = matrix%matrix_struct%descriptor(:)
      descz(:) = eigenvectors%matrix_struct%descriptor(:)

      info = -1
      IF (PRESENT(il) .AND. PRESENT(iu)) THEN
         dlaf_name = 'pzheevd_partial_dlaf'
         CALL timeset(dlaf_name, dlaf_handle)
         CALL dlaf_pzheevd_partial_spectrum(uplo, n, a, 1, 1, desca, eigenvalues, z, 1, 1, descz, il, iu, info)
      ELSE
         dlaf_name = 'pzheevd_dlaf'
         CALL timeset(dlaf_name, dlaf_handle)
         CALL dlaf_pzheevd(uplo, n, a, 1, 1, desca, eigenvalues, z, 1, 1, descz, info)
      END IF
      CALL timestop(dlaf_handle)

      IF (info /= 0) THEN
         IF (PRESENT(il) .AND. PRESENT(iu)) THEN
            WRITE (message, "(A,I0,A)") &
               "ERROR in DLAF_PZHEEVD_PARTIAL_SPECTRUM: Eigensolver failed (INFO = ", info, ")"
         ELSE
            WRITE (message, "(A,I0,A)") "ERROR in DLAF_PZHEEVD: Eigensolver failed (INFO = ", info, ")"
         END IF
         CPABORT(TRIM(message))
      END IF
#else
      MARK_USED(a)
      MARK_USED(z)
      MARK_USED(desca)
      MARK_USED(descz)
      MARK_USED(dlaf_name)
      MARK_USED(dlaf_handle)
      MARK_USED(matrix)
      MARK_USED(eigenvectors)
      MARK_USED(eigenvalues)
      MARK_USED(uplo)
      MARK_USED(n)
      MARK_USED(info)
      MARK_USED(message)
      MARK_USED(blacs_context)
      MARK_USED(il)
      MARK_USED(iu)
      CPABORT("CP2K compiled without DLAF library.")
#endif

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_diag_dlaf_base

!***************************************************************************************************
!> \brief DLA-Future generalized eigensolver for complex Hermitian matrices
!> \param amatrix ...
!> \param bmatrix ...
!> \param eigenvectors ...
!> \param eigenvalues ...
!> \param il 1-based index of the smallest eigenvalue to compute (optional, for partial spectrum)
!> \param iu 1-based index of the largest eigenvalue to compute (optional, for partial spectrum)
!> \author Rocco Meli
! **************************************************************************************************
   SUBROUTINE cp_cfm_diag_gen_dlaf_base(amatrix, bmatrix, eigenvectors, eigenvalues, il, iu)
      TYPE(cp_cfm_type), INTENT(IN)                      :: amatrix, bmatrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT), TARGET   :: eigenvalues
      INTEGER(KIND=int_8), INTENT(IN), OPTIONAL          :: il, iu

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_diag_gen_dlaf_base'
      CHARACTER, PARAMETER                               :: uplo = 'L'

      CHARACTER(LEN=100)                                 :: message
      CHARACTER(LEN=25)                                  :: dlaf_name
      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, b, z
      INTEGER                                            :: blacs_context, dlaf_handle, handle, n
      INTEGER, DIMENSION(9)                              :: desca, descb, descz
      INTEGER, TARGET                                    :: info

      CALL timeset(routineN, handle)

#if defined(__DLAF)
      ! DLAF needs the lower triangular part
      ! Use eigenvectors matrix as workspace
      CALL cp_cfm_uplo_to_full(amatrix, eigenvectors)
      CALL cp_cfm_uplo_to_full(bmatrix, eigenvectors)

      ! Create DLAF grid from BLACS context (if already present, does nothing)
      blacs_context = amatrix%matrix_struct%context%get_handle()
      CALL cp_dlaf_create_grid(blacs_context)

      n = amatrix%matrix_struct%nrow_global

      a => amatrix%local_data
      b => bmatrix%local_data
      z => eigenvectors%local_data

      desca(:) = amatrix%matrix_struct%descriptor(:)
      descb(:) = bmatrix%matrix_struct%descriptor(:)
      descz(:) = eigenvectors%matrix_struct%descriptor(:)

      info = -1
      IF (PRESENT(il) .AND. PRESENT(iu)) THEN
         dlaf_name = 'pzhegvd_partial_dlaf'
         CALL timeset(dlaf_name, dlaf_handle)
         CALL dlaf_pzhegvd_partial_spectrum(uplo, n, a, 1, 1, desca, b, 1, 1, descb, &
                                            eigenvalues, z, 1, 1, descz, il, iu, info)
      ELSE
         dlaf_name = 'pzhegvd_dlaf'
         CALL timeset(dlaf_name, dlaf_handle)
         CALL dlaf_pzhegvd(uplo, n, a, 1, 1, desca, b, 1, 1, descb, eigenvalues, z, 1, 1, descz, info)
      END IF
      CALL timestop(dlaf_handle)

      IF (info /= 0) THEN
         IF (PRESENT(il) .AND. PRESENT(iu)) THEN
            WRITE (message, "(A,I0,A)") &
               "ERROR in DLAF_PZHEGVD_PARTIAL_SPECTRUM: Generalized Eigensolver failed (INFO = ", info, ")"
         ELSE
            WRITE (message, "(A,I0,A)") &
               "ERROR in DLAF_PZHEGVD: Generalized Eigensolver failed (INFO = ", info, ")"
         END IF
         CPABORT(TRIM(message))
      END IF
#else
      MARK_USED(a)
      MARK_USED(b)
      MARK_USED(z)
      MARK_USED(desca)
      MARK_USED(descb)
      MARK_USED(descz)
      MARK_USED(dlaf_name)
      MARK_USED(dlaf_handle)
      MARK_USED(amatrix)
      MARK_USED(bmatrix)
      MARK_USED(eigenvectors)
      MARK_USED(eigenvalues)
      MARK_USED(uplo)
      MARK_USED(n)
      MARK_USED(info)
      MARK_USED(message)
      MARK_USED(blacs_context)
      MARK_USED(il)
      MARK_USED(iu)
      CPABORT("CP2K compiled without DLAF library.")
#endif

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_diag_gen_dlaf_base

END MODULE cp_cfm_dlaf_api
