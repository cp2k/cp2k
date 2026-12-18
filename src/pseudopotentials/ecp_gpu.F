!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Host bindings for the CUDA and HIP entry points in ecp_gpu.h.
! **************************************************************************************************
MODULE ecp_gpu
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
   USE iso_c_binding, ONLY: c_double, c_int, c_ptr
#endif
   IMPLICIT NONE
   PRIVATE

#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
   PUBLIC :: cp2k_ecp_job, cp2k_ecp_batch, cp2k_ecp_relativistic, cp2k_ecp_release, cp2k_upf_moments

   TYPE, BIND(C) :: cp2k_ecp_job
      INTEGER(c_int) :: nr, nh, order, k, np, nangle, nterm, forces
      TYPE(c_ptr) :: nodes, weights, exps, angles, columns, terms, coeff, density, v, gradient
      INTEGER(c_int) :: compact, nweights, nl
      TYPE(c_ptr) :: row_map, ranks
   END TYPE cp2k_ecp_job
   INTERFACE
      INTEGER(c_int) FUNCTION cp2k_ecp_batch(count, jobs) BIND(C, name="cp2k_ecp_batch")
         IMPORT :: c_int, cp2k_ecp_job
         INTEGER(c_int), VALUE :: count
         TYPE(cp2k_ecp_job), INTENT(IN) :: jobs(*)
      END FUNCTION cp2k_ecp_batch
      INTEGER(c_int) FUNCTION cp2k_ecp_relativistic(job, l, na, nc, metric, scale, op, v) BIND(C, name="cp2k_ecp_relativistic")
         IMPORT :: c_int, c_double, cp2k_ecp_job
         TYPE(cp2k_ecp_job), INTENT(IN) :: job
         INTEGER(c_int), VALUE :: l, na, nc
         REAL(c_double), INTENT(IN) :: metric(*), SCALE(*), op(*)
         REAL(c_double), INTENT(OUT) :: v(*)
      END FUNCTION cp2k_ecp_relativistic
      INTEGER(C_INT) FUNCTION cp2k_upf_moments(nr, nb, np, degree, nh, distance, nodes, beta, zeta, moments) &
         BIND(C, name="cp2k_upf_moments")
         IMPORT :: C_DOUBLE, C_INT
         INTEGER(C_INT), VALUE :: nr, nb, np, degree, nh
         REAL(C_DOUBLE), VALUE :: distance
         REAL(C_DOUBLE), INTENT(IN) :: nodes(*), beta(*), zeta(*)
         REAL(C_DOUBLE), INTENT(OUT) :: moments(*)
      END FUNCTION cp2k_upf_moments
      SUBROUTINE cp2k_ecp_release() BIND(C, name="cp2k_ecp_release")
      END SUBROUTINE cp2k_ecp_release
   END INTERFACE
#endif
END MODULE ecp_gpu
