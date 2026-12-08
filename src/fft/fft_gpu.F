!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \note
!> This module contains routines necessary to operate on plane waves on GPUs
!     >  independently of the GPU platform.
!> \par History
!>      BGL (06-Mar-2008)  : Created
!>      AG  (18-May-2012)  : Refacturing:
!>                           - added explicit interfaces to C routines
!>                           - enable double precision complex transformations
!>      AG  (11-Sept-2012) : Modifications:
!>                          - use pointers if precision mapping is not required
!>                          - use OMP for mapping
!>      MT  (Jan 2022)     : Modifications
!>                          - use a generic interface for fft calls to GPUs
!>                          - Support both Nvidia and AMD GPUs. Other GPUs manufacturers
!>                            can be added easily.
!> \author Benjamin G. Levine
! **************************************************************************************************
MODULE fft_gpu
   USE ISO_C_BINDING,                   ONLY: C_BOOL,&
                                              C_DOUBLE,&
                                              C_INT,&
                                              C_LOC,&
                                              C_NULL_PTR,&
                                              C_PTR
   USE fft_tools,                       ONLY: &
        cube_transpose_1, cube_transpose_2, fft_scratch_sizes, fft_scratch_type, get_fft_scratch, &
        release_fft_scratch, x_to_yz, xz_to_yz, yz_to_x, yz_to_xz
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_zero
   USE message_passing,                 ONLY: mp_cart_type
   USE pw_grid_types,                   ONLY: FULLSPACE,&
                                              pw_grid_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: fft_gpu_r3dc1d_3d
   PUBLIC :: fft_gpu_c1dr3d_3d
   PUBLIC :: fft_gpu_r3dc1d_3d_ps
   PUBLIC :: fft_gpu_c1dr3d_3d_ps
   PUBLIC :: fft_gpu_xc_pw_divergence_ps, fft_gpu_xc_pw_gradient_ps, &
             fft_gpu_xc_mgga_fused_ps, fft_gpu_xc_mgga_fused_gspace_ps, &
             fft_gpu_xc_mgga_fused_uks_gspace_ps

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'fft_gpu'
   LOGICAL, PARAMETER, PRIVATE :: debug_this_module = .FALSE.

CONTAINS

! **************************************************************************************************
!> \brief perform an fft followed by a gather on the gpu
!> \param pw1 ...
!> \param pw2 ...
!> \author Benjamin G Levine
! **************************************************************************************************
   SUBROUTINE fft_gpu_r3dc1d_3d(pw1, pw2)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: pw1
      TYPE(pw_c1d_gs_type), INTENT(INOUT)                :: pw2

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fft_gpu_r3dc1d_3d'

      COMPLEX(KIND=dp), POINTER                          :: ptr_pwout
      INTEGER                                            :: handle, l1, l2, l3, ngpts
      INTEGER, DIMENSION(:), POINTER                     :: npts
      INTEGER, POINTER                                   :: ptr_ghatmap
      REAL(KIND=dp)                                      :: scale
      REAL(KIND=dp), POINTER                             :: ptr_pwin
      INTERFACE
         SUBROUTINE fft_gpu_cfffg_c(din, zout, ghatmap, npts, ngpts, scale) BIND(C, name="fft_gpu_cfffg")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: din
            TYPE(C_PTR), VALUE                           :: zout
            TYPE(C_PTR), INTENT(IN), VALUE               :: ghatmap
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: ngpts
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: scale

         END SUBROUTINE fft_gpu_cfffg_c
      END INTERFACE

      CALL timeset(routineN, handle)

      scale = 1.0_dp/REAL(pw1%pw_grid%ngpts, KIND=dp)

      ngpts = SIZE(pw2%pw_grid%gsq)
      l1 = LBOUND(pw1%array, 1)
      l2 = LBOUND(pw1%array, 2)
      l3 = LBOUND(pw1%array, 3)
      npts => pw1%pw_grid%npts

      ! pointers to data arrays
      ptr_pwin => pw1%array(l1, l2, l3)
      ptr_pwout => pw2%array(1)

      ! pointer to map array
      ptr_ghatmap => pw2%pw_grid%g_hatmap(1, 1)

      ! invoke the combined transformation
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
      CALL fft_gpu_cfffg_c(c_loc(ptr_pwin), c_loc(ptr_pwout), c_loc(ptr_ghatmap), npts, ngpts, scale)
#else
      CPABORT("Compiled without pw offloading.")
#endif

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_r3dc1d_3d

! **************************************************************************************************
!> \brief perform an scatter followed by a fft on the gpu
!> \param pw1 ...
!> \param pw2 ...
!> \author Benjamin G Levine
! **************************************************************************************************
   SUBROUTINE fft_gpu_c1dr3d_3d(pw1, pw2)
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: pw1
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: pw2

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fft_gpu_c1dr3d_3d'

      COMPLEX(KIND=dp), POINTER                          :: ptr_pwin
      INTEGER                                            :: handle, l1, l2, l3, ngpts, nmaps
      INTEGER, DIMENSION(:), POINTER                     :: npts
      INTEGER, POINTER                                   :: ptr_ghatmap
      REAL(KIND=dp)                                      :: scale
      REAL(KIND=dp), POINTER                             :: ptr_pwout
      INTERFACE
         SUBROUTINE fft_gpu_sfffc_c(zin, dout, ghatmap, npts, ngpts, nmaps, scale) BIND(C, name="fft_gpu_sfffc")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: zin
            TYPE(C_PTR), VALUE                           :: dout
            TYPE(C_PTR), INTENT(IN), VALUE               :: ghatmap
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: ngpts, nmaps
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: scale
         END SUBROUTINE fft_gpu_sfffc_c
      END INTERFACE

      CALL timeset(routineN, handle)

      scale = 1.0_dp

      ngpts = SIZE(pw1%pw_grid%gsq)
      l1 = LBOUND(pw2%array, 1)
      l2 = LBOUND(pw2%array, 2)
      l3 = LBOUND(pw2%array, 3)
      npts => pw1%pw_grid%npts

      ! pointers to data arrays
      ptr_pwin => pw1%array(1)
      ptr_pwout => pw2%array(l1, l2, l3)

      ! pointer to map array
      nmaps = SIZE(pw1%pw_grid%g_hatmap, 2)
      ptr_ghatmap => pw1%pw_grid%g_hatmap(1, 1)

      ! invoke the combined transformation
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
      CALL fft_gpu_sfffc_c(c_loc(ptr_pwin), c_loc(ptr_pwout), c_loc(ptr_ghatmap), npts, ngpts, nmaps, scale)
#else
      CPABORT("Compiled without pw offloading")
#endif

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_c1dr3d_3d

! **************************************************************************************************
!> \brief perform an parallel fft followed by a gather on the gpu
!> \param pw1 ...
!> \param pw2 ...
!> \author Andreas Gloess
! **************************************************************************************************
   SUBROUTINE fft_gpu_r3dc1d_3d_ps(pw1, pw2)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: pw1
      TYPE(pw_c1d_gs_type), INTENT(INOUT)                :: pw2

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fft_gpu_r3dc1d_3d_ps'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: grays, pbuf, qbuf, rbuf, sbuf
      COMPLEX(KIND=dp), DIMENSION(:, :, :), POINTER      :: tbuf
      COMPLEX(KIND=dp), POINTER                          :: ptr_zout
      INTEGER                                            :: g_pos, handle, ip, ix, l1, l2, l3, lg, &
                                                            lmax, mg, mmax, mpr, mx2, mz2, n1, n2, &
                                                            ngpts, ngpts_gs, nm, nmax, nr, &
                                                            numtask, nx_loc, rp
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: p2p, rcount, rdispl, scount, sdispl
      INTEGER, DIMENSION(2)                              :: r_dim, r_pos
      INTEGER, DIMENSION(:), POINTER                     :: n, nloc, nyzray
      INTEGER, DIMENSION(:, :, :, :), POINTER            :: bo
      INTEGER, POINTER                                   :: ptr_ghatmap, ptr_nray, ptr_yzp
      REAL(KIND=dp)                                      :: scale
      REAL(KIND=dp), POINTER                             :: ptr_din
      TYPE(fft_scratch_sizes)                            :: fft_scratch_size
      TYPE(fft_scratch_type), POINTER                    :: fft_scratch
      TYPE(mp_cart_type)                                 :: rs_group
      INTERFACE
         SUBROUTINE fft_gpu_r3dc1d_200_c(din, zout, ghatmap, npts_loc, npts_glob, mmax, ngpts, scale, &
                                         yzp, nray, nm, np, scount, sdispl, rcount, rdispl, fcomm) &
            BIND(C, name="fft_gpu_r3dc1d_200_c")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: din, ghatmap, yzp, nray
            TYPE(C_PTR), VALUE                           :: zout
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts_loc, npts_glob, scount, sdispl, rcount, rdispl
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: mmax, ngpts, nm, np, fcomm
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: scale
         END SUBROUTINE fft_gpu_r3dc1d_200_c
      END INTERFACE

      CALL timeset(routineN, handle)

      scale = 1.0_dp/REAL(pw1%pw_grid%ngpts, KIND=dp)

      ! dimensions
      n => pw1%pw_grid%npts
      nloc => pw1%pw_grid%npts_local
      grays => pw1%pw_grid%grays
      ngpts = nloc(1)*nloc(2)*nloc(3)

      !..transform
      IF (pw1%pw_grid%para%ray_distribution) THEN
         rs_group = pw1%pw_grid%para%group
         nyzray => pw1%pw_grid%para%nyzray
         bo => pw1%pw_grid%para%bo

         g_pos = rs_group%mepos
         numtask = rs_group%num_pe
         r_dim = rs_group%num_pe_cart
         r_pos = rs_group%mepos_cart

         lg = SIZE(grays, 1)
         mg = SIZE(grays, 2)
         mmax = MAX(mg, 1)
         lmax = MAX(lg, (ngpts/mmax + 1))

         ALLOCATE (p2p(0:numtask - 1))

         CALL rs_group%rank_compare(rs_group, p2p)

         rp = p2p(g_pos)
         mx2 = bo(2, 1, rp, 2) - bo(1, 1, rp, 2) + 1
         mz2 = bo(2, 3, rp, 2) - bo(1, 3, rp, 2) + 1
         n1 = MAXVAL(bo(2, 1, :, 1) - bo(1, 1, :, 1) + 1)
         n2 = MAXVAL(bo(2, 2, :, 1) - bo(1, 2, :, 1) + 1)
         nmax = MAX((2*n2)/numtask, 2)*mx2*mz2
         nmax = MAX(nmax, n1*MAXVAL(nyzray))

         fft_scratch_size%nx = nloc(1)
         fft_scratch_size%ny = nloc(2)
         fft_scratch_size%nz = nloc(3)
         fft_scratch_size%lmax = lmax
         fft_scratch_size%mmax = mmax
         fft_scratch_size%mx1 = bo(2, 1, rp, 1) - bo(1, 1, rp, 1) + 1
         fft_scratch_size%mx2 = mx2
         fft_scratch_size%my1 = bo(2, 2, rp, 1) - bo(1, 2, rp, 1) + 1
         fft_scratch_size%mz2 = mz2
         fft_scratch_size%lg = lg
         fft_scratch_size%mg = mg
         fft_scratch_size%nbx = MAXVAL(bo(2, 1, :, 2))
         fft_scratch_size%nbz = MAXVAL(bo(2, 3, :, 2))
         fft_scratch_size%mcz1 = MAXVAL(bo(2, 3, :, 1) - bo(1, 3, :, 1) + 1)
         fft_scratch_size%mcx2 = MAXVAL(bo(2, 1, :, 2) - bo(1, 1, :, 2) + 1)
         fft_scratch_size%mcz2 = MAXVAL(bo(2, 3, :, 2) - bo(1, 3, :, 2) + 1)
         fft_scratch_size%nmax = nmax
         fft_scratch_size%nmray = MAXVAL(nyzray)
         fft_scratch_size%nyzray = nyzray(g_pos)
         fft_scratch_size%rs_group = rs_group
         fft_scratch_size%g_pos = g_pos
         fft_scratch_size%r_pos = r_pos
         fft_scratch_size%r_dim = r_dim
         fft_scratch_size%numtask = numtask

         IF (r_dim(2) > 1) THEN
            !
            ! real space is distributed over x and y coordinate
            ! we have two stages of communication
            !
            IF (r_dim(1) == 1) THEN
               CPABORT("This processor distribution is not supported.")
            END IF

            CALL get_fft_scratch(fft_scratch, tf_type=300, n=n, fft_sizes=fft_scratch_size)

            ! assign buffers
            qbuf => fft_scratch%p2buf
            rbuf => fft_scratch%p3buf
            pbuf => fft_scratch%p4buf
            sbuf => fft_scratch%p5buf

            ! FFT along z
            CALL fft_gpu_cf(pw1, qbuf)

            ! Exchange data ( transpose of matrix )
            CALL cube_transpose_2(qbuf, bo(:, :, :, 1), bo(:, :, :, 2), rbuf, fft_scratch)

            ! FFT along y
            ! use the inbuild fft-lib
            ! CALL fft_1d(fft_scratch%fft_plan(2), rbuf, pbuf, 1.0_dp, stat)
            ! or cufft (works faster, but is only faster if plans are stored)
            CALL fft_gpu_1d_local(rbuf, pbuf, +1, n(2), mx2*mz2)

            ! Exchange data ( transpose of matrix ) and sort
            CALL xz_to_yz(pbuf, rs_group, r_dim, g_pos, p2p, pw1%pw_grid%para%yzp, nyzray, &
                          bo(:, :, :, 2), sbuf, fft_scratch)

            ! FFT along x
            CALL fft_gpu_fg(sbuf, pw2, scale)

            CALL release_fft_scratch(fft_scratch)

         ELSE
            !
            ! real space is only distributed over x coordinate
            ! we have one stage of communication, after the transform of
            ! direction x
            !

            ! GPU-resident distributed 3D forward FFT (NVLink CUDA-aware MPI_Alltoallv)
            ALLOCATE (scount(0:numtask - 1), sdispl(0:numtask - 1), rcount(0:numtask - 1), rdispl(0:numtask - 1))
            mpr = p2p(g_pos)
            nm = MAXVAL(nyzray(0:numtask - 1))
            nr = nyzray(g_pos)
            nx_loc = bo(2, 1, mpr, 2) - bo(1, 1, mpr, 2) + 1
            DO ip = 0, numtask - 1
               scount(ip) = nyzray(ip)*nx_loc
               sdispl(ip) = nm*nx_loc*ip
               ix = p2p(ip)
               rcount(ip) = nr*(bo(2, 1, ix, 2) - bo(1, 1, ix, 2) + 1)
               rdispl(ip) = nr*(bo(1, 1, ix, 2) - 1)
            END DO
            l1 = LBOUND(pw1%array, 1)
            l2 = LBOUND(pw1%array, 2)
            l3 = LBOUND(pw1%array, 3)
            ptr_din => pw1%array(l1, l2, l3)
            ngpts_gs = SIZE(pw2%pw_grid%gsq)
            ptr_zout => pw2%array(1)
            ptr_ghatmap => pw2%pw_grid%g_hatmap(1, 1)
            ptr_yzp => pw1%pw_grid%para%yzp(1, 1, 0)
            ptr_nray => nyzray(0)
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel)
            CALL fft_gpu_r3dc1d_200_c(c_loc(ptr_din), c_loc(ptr_zout), c_loc(ptr_ghatmap), &
                                      nloc, n, mmax, ngpts_gs, scale, &
                                      c_loc(ptr_yzp), c_loc(ptr_nray), nm, numtask, &
                                      scount, sdispl, rcount, rdispl, rs_group%get_handle())
#else
            CALL get_fft_scratch(fft_scratch, tf_type=200, n=n, fft_sizes=fft_scratch_size)
            tbuf => fft_scratch%tbuf
            sbuf => fft_scratch%r1buf
            CALL fft_gpu_cff(pw1, tbuf)
            CALL yz_to_x(tbuf, rs_group, g_pos, p2p, pw1%pw_grid%para%yzp, nyzray, &
                         bo(:, :, :, 2), sbuf, fft_scratch)
            CALL fft_gpu_fg(sbuf, pw2, scale)
            CALL release_fft_scratch(fft_scratch)
#endif
            DEALLOCATE (scount, sdispl, rcount, rdispl)

         END IF

         DEALLOCATE (p2p)

!--------------------------------------------------------------------------
      ELSE
         CPABORT("Not implemented (no ray_distr.) in: fft_gpu_r3dc1d_3d_ps.")
      END IF

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_r3dc1d_3d_ps

! **************************************************************************************************
!> \brief perform an parallel scatter followed by a fft on the gpu
!> \param pw1 ...
!> \param pw2 ...
!> \author Andreas Gloess
! **************************************************************************************************
   SUBROUTINE fft_gpu_c1dr3d_3d_ps(pw1, pw2)
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: pw1
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: pw2

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fft_gpu_c1dr3d_3d_ps'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: grays, pbuf, qbuf, rbuf, sbuf
      COMPLEX(KIND=dp), DIMENSION(:, :, :), POINTER      :: tbuf
      COMPLEX(KIND=dp), POINTER                          :: ptr_zin
      INTEGER                                            :: g_pos, handle, ip, ix, l1, l2, l3, lg, &
                                                            lmax, mg, mmax, mpr, mx2, mz2, n1, n2, &
                                                            ngpts, ngpts_gs, nm, nmaps, nmax, nr, &
                                                            numtask, nx_loc, rp
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: p2p, rcount, rdispl, scount, sdispl
      INTEGER, DIMENSION(2)                              :: r_dim, r_pos
      INTEGER, DIMENSION(:), POINTER                     :: n, nloc, nyzray
      INTEGER, DIMENSION(:, :, :, :), POINTER            :: bo
      INTEGER, POINTER                                   :: ptr_ghatmap, ptr_nray, ptr_yzp
      REAL(KIND=dp)                                      :: scale
      REAL(KIND=dp), POINTER                             :: ptr_dout
      TYPE(fft_scratch_sizes)                            :: fft_scratch_size
      TYPE(fft_scratch_type), POINTER                    :: fft_scratch
      TYPE(mp_cart_type)                                 :: rs_group
      INTERFACE
         SUBROUTINE fft_gpu_c1dr3d_200_c(zin, dout, ghatmap, npts_loc, npts_glob, mmax, ngpts, nmaps, scale, &
                                         yzp, nray, nm, np, scount, sdispl, rcount, rdispl, fcomm) &
            BIND(C, name="fft_gpu_c1dr3d_200_c")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: zin, ghatmap, yzp, nray
            TYPE(C_PTR), VALUE                           :: dout
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts_loc, npts_glob, scount, sdispl, rcount, rdispl
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: mmax, ngpts, nmaps, nm, np, fcomm
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: scale
         END SUBROUTINE fft_gpu_c1dr3d_200_c
      END INTERFACE

      CALL timeset(routineN, handle)

      scale = 1.0_dp

      ! dimensions
      n => pw1%pw_grid%npts
      nloc => pw1%pw_grid%npts_local
      grays => pw1%pw_grid%grays
      ngpts = nloc(1)*nloc(2)*nloc(3)

      !..transform
      IF (pw1%pw_grid%para%ray_distribution) THEN
         rs_group = pw1%pw_grid%para%group
         nyzray => pw1%pw_grid%para%nyzray
         bo => pw1%pw_grid%para%bo

         g_pos = rs_group%mepos
         numtask = rs_group%num_pe
         r_dim = rs_group%num_pe_cart
         r_pos = rs_group%mepos_cart

         lg = SIZE(grays, 1)
         mg = SIZE(grays, 2)
         mmax = MAX(mg, 1)
         lmax = MAX(lg, (ngpts/mmax + 1))

         ALLOCATE (p2p(0:numtask - 1))

         CALL rs_group%rank_compare(rs_group, p2p)

         rp = p2p(g_pos)
         mx2 = bo(2, 1, rp, 2) - bo(1, 1, rp, 2) + 1
         mz2 = bo(2, 3, rp, 2) - bo(1, 3, rp, 2) + 1
         n1 = MAXVAL(bo(2, 1, :, 1) - bo(1, 1, :, 1) + 1)
         n2 = MAXVAL(bo(2, 2, :, 1) - bo(1, 2, :, 1) + 1)
         nmax = MAX((2*n2)/numtask, 2)*mx2*mz2
         nmax = MAX(nmax, n1*MAXVAL(nyzray))

         fft_scratch_size%nx = nloc(1)
         fft_scratch_size%ny = nloc(2)
         fft_scratch_size%nz = nloc(3)
         fft_scratch_size%lmax = lmax
         fft_scratch_size%mmax = mmax
         fft_scratch_size%mx1 = bo(2, 1, rp, 1) - bo(1, 1, rp, 1) + 1
         fft_scratch_size%mx2 = mx2
         fft_scratch_size%my1 = bo(2, 2, rp, 1) - bo(1, 2, rp, 1) + 1
         fft_scratch_size%mz2 = mz2
         fft_scratch_size%lg = lg
         fft_scratch_size%mg = mg
         fft_scratch_size%nbx = MAXVAL(bo(2, 1, :, 2))
         fft_scratch_size%nbz = MAXVAL(bo(2, 3, :, 2))
         fft_scratch_size%mcz1 = MAXVAL(bo(2, 3, :, 1) - bo(1, 3, :, 1) + 1)
         fft_scratch_size%mcx2 = MAXVAL(bo(2, 1, :, 2) - bo(1, 1, :, 2) + 1)
         fft_scratch_size%mcz2 = MAXVAL(bo(2, 3, :, 2) - bo(1, 3, :, 2) + 1)
         fft_scratch_size%nmax = nmax
         fft_scratch_size%nmray = MAXVAL(nyzray)
         fft_scratch_size%nyzray = nyzray(g_pos)
         fft_scratch_size%rs_group = rs_group
         fft_scratch_size%g_pos = g_pos
         fft_scratch_size%r_pos = r_pos
         fft_scratch_size%r_dim = r_dim
         fft_scratch_size%numtask = numtask

         IF (r_dim(2) > 1) THEN
            !
            ! real space is distributed over x and y coordinate
            ! we have two stages of communication
            !
            IF (r_dim(1) == 1) THEN
               CPABORT("This processor distribution is not supported.")
            END IF

            CALL get_fft_scratch(fft_scratch, tf_type=300, n=n, fft_sizes=fft_scratch_size)

            ! assign buffers
            pbuf => fft_scratch%p7buf
            qbuf => fft_scratch%p4buf
            rbuf => fft_scratch%p3buf
            sbuf => fft_scratch%p2buf

            ! FFT along x
            CALL fft_gpu_sf(pw1, pbuf, scale)

            ! Exchange data ( transpose of matrix ) and sort
            CALL yz_to_xz(pbuf, rs_group, r_dim, g_pos, p2p, pw1%pw_grid%para%yzp, nyzray, &
                          bo(:, :, :, 2), qbuf, fft_scratch)

            ! FFT along y
            ! use the inbuild fft-lib
            ! CALL fft_1d(fft_scratch%fft_plan(5), qbuf, rbuf, 1.0_dp, stat)
            ! or cufft (works faster, but is only faster if plans are stored)
            CALL fft_gpu_1d_local(qbuf, rbuf, -1, n(2), mx2*mz2)

            ! Exchange data ( transpose of matrix )
            IF (pw1%pw_grid%grid_span /= FULLSPACE) sbuf = z_zero

            CALL cube_transpose_1(rbuf, bo(:, :, :, 2), bo(:, :, :, 1), sbuf, fft_scratch)

            ! FFT along z
            CALL fft_gpu_fc(sbuf, pw2)

            CALL release_fft_scratch(fft_scratch)

         ELSE
            !
            ! real space is only distributed over x coordinate
            ! we have one stage of communication, after the transform of
            ! direction x
            !

            ! GPU-resident distributed 3D backward FFT (NVLink CUDA-aware MPI_Alltoallv)
            ALLOCATE (scount(0:numtask - 1), sdispl(0:numtask - 1), rcount(0:numtask - 1), rdispl(0:numtask - 1))
            mpr = p2p(g_pos)
            nm = MAXVAL(nyzray(0:numtask - 1))
            nr = nyzray(g_pos)
            nx_loc = bo(2, 1, mpr, 2) - bo(1, 1, mpr, 2) + 1
            DO ip = 0, numtask - 1
               ix = p2p(ip)
               scount(ip) = nr*(bo(2, 1, ix, 2) - bo(1, 1, ix, 2) + 1)
               sdispl(ip) = nr*(bo(1, 1, ix, 2) - 1)
               rcount(ip) = nyzray(ip)*nx_loc
               rdispl(ip) = nm*nx_loc*ip
            END DO
            l1 = LBOUND(pw2%array, 1)
            l2 = LBOUND(pw2%array, 2)
            l3 = LBOUND(pw2%array, 3)
            ptr_dout => pw2%array(l1, l2, l3)
            ngpts_gs = SIZE(pw1%pw_grid%gsq)
            nmaps = SIZE(pw1%pw_grid%g_hatmap, 2)
            ptr_zin => pw1%array(1)
            ptr_ghatmap => pw1%pw_grid%g_hatmap(1, 1)
            ptr_yzp => pw1%pw_grid%para%yzp(1, 1, 0)
            ptr_nray => nyzray(0)
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel)
            CALL fft_gpu_c1dr3d_200_c(c_loc(ptr_zin), c_loc(ptr_dout), c_loc(ptr_ghatmap), &
                                      nloc, n, mmax, ngpts_gs, nmaps, scale, &
                                      c_loc(ptr_yzp), c_loc(ptr_nray), nm, numtask, &
                                      scount, sdispl, rcount, rdispl, rs_group%get_handle())
#else
            CALL get_fft_scratch(fft_scratch, tf_type=200, n=n, fft_sizes=fft_scratch_size)
            sbuf => fft_scratch%r1buf
            tbuf => fft_scratch%tbuf
            CALL fft_gpu_sf(pw1, sbuf, scale)
            IF (pw1%pw_grid%grid_span /= FULLSPACE) tbuf = z_zero
            CALL x_to_yz(sbuf, rs_group, g_pos, p2p, pw1%pw_grid%para%yzp, nyzray, &
                         bo(:, :, :, 2), tbuf, fft_scratch)
            CALL fft_gpu_ffc(tbuf, pw2)
            CALL release_fft_scratch(fft_scratch)
#endif
            DEALLOCATE (scount, sdispl, rcount, rdispl)

         END IF

         DEALLOCATE (p2p)

!--------------------------------------------------------------------------
      ELSE
         CPABORT("Not implemented (no ray_distr.) in: fft_gpu_c1dr3d_3d_ps.")
      END IF

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_c1dr3d_3d_ps

! **************************************************************************************************
!> \brief perform a parallel real_to_complex copy followed by a 2D-FFT on the gpu
!> \param pw1 ...
!> \param pwbuf ...
!> \author Andreas Gloess
! **************************************************************************************************
   SUBROUTINE fft_gpu_cff(pw1, pwbuf)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: pw1
      COMPLEX(KIND=dp), DIMENSION(:, :, :), &
         INTENT(INOUT), TARGET                           :: pwbuf

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fft_gpu_cff'

      COMPLEX(KIND=dp), POINTER                          :: ptr_pwout
      INTEGER                                            :: handle, l1, l2, l3
      INTEGER, DIMENSION(:), POINTER                     :: npts
      REAL(KIND=dp), POINTER                             :: ptr_pwin
      INTERFACE
         SUBROUTINE fft_gpu_cff_c(din, zout, npts) BIND(C, name="fft_gpu_cff")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: din
            TYPE(C_PTR), VALUE                           :: zout
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts
         END SUBROUTINE fft_gpu_cff_c
      END INTERFACE

      CALL timeset(routineN, handle)

      ! dimensions
      npts => pw1%pw_grid%npts_local
      l1 = LBOUND(pw1%array, 1)
      l2 = LBOUND(pw1%array, 2)
      l3 = LBOUND(pw1%array, 3)

      ! pointers to data arrays
      ptr_pwin => pw1%array(l1, l2, l3)
      ptr_pwout => pwbuf(1, 1, 1)

      ! invoke the combined transformation
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
      CALL fft_gpu_cff_c(c_loc(ptr_pwin), c_loc(ptr_pwout), npts)
#else
      CPABORT("Compiled without pw offloading")
#endif

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_cff

! **************************************************************************************************
!> \brief perform a parallel 2D-FFT followed by a complex_to_real copy on the gpu
!> \param pwbuf ...
!> \param pw2 ...
!> \author Andreas Gloess
! **************************************************************************************************
   SUBROUTINE fft_gpu_ffc(pwbuf, pw2)
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         TARGET                                          :: pwbuf
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: pw2

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fft_gpu_ffc'

      COMPLEX(KIND=dp), POINTER                          :: ptr_pwin
      INTEGER                                            :: handle, l1, l2, l3
      INTEGER, DIMENSION(:), POINTER                     :: npts
      REAL(KIND=dp), POINTER                             :: ptr_pwout
      INTERFACE
         SUBROUTINE fft_gpu_ffc_c(zin, dout, npts) BIND(C, name="fft_gpu_ffc")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: zin
            TYPE(C_PTR), VALUE                           :: dout
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts
         END SUBROUTINE fft_gpu_ffc_c
      END INTERFACE

      CALL timeset(routineN, handle)

      ! dimensions
      npts => pw2%pw_grid%npts_local
      l1 = LBOUND(pw2%array, 1)
      l2 = LBOUND(pw2%array, 2)
      l3 = LBOUND(pw2%array, 3)

      ! pointers to data arrays
      ptr_pwin => pwbuf(1, 1, 1)
      ptr_pwout => pw2%array(l1, l2, l3)

      ! invoke the combined transformation
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
      CALL fft_gpu_ffc_c(c_loc(ptr_pwin), c_loc(ptr_pwout), npts)
#else
      CPABORT("Compiled without pw offloading")
#endif

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_ffc

! **************************************************************************************************
!> \brief perform a parallel real_to_complex copy followed by a 1D-FFT on the gpu
!> \param pw1 ...
!> \param pwbuf ...
!> \author Andreas Gloess
! **************************************************************************************************
   SUBROUTINE fft_gpu_cf(pw1, pwbuf)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: pw1
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         TARGET                                          :: pwbuf

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fft_gpu_cf'

      COMPLEX(KIND=dp), POINTER                          :: ptr_pwout
      INTEGER                                            :: handle, l1, l2, l3
      INTEGER, DIMENSION(:), POINTER                     :: npts
      REAL(KIND=dp), POINTER                             :: ptr_pwin
      INTERFACE
         SUBROUTINE fft_gpu_cf_c(din, zout, npts) BIND(C, name="fft_gpu_cf")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: din
            TYPE(C_PTR), VALUE                           :: zout
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts
         END SUBROUTINE fft_gpu_cf_c
      END INTERFACE

      CALL timeset(routineN, handle)

      ! dimensions
      npts => pw1%pw_grid%npts_local
      l1 = LBOUND(pw1%array, 1)
      l2 = LBOUND(pw1%array, 2)
      l3 = LBOUND(pw1%array, 3)

      ! pointers to data arrays
      ptr_pwin => pw1%array(l1, l2, l3)
      ptr_pwout => pwbuf(1, 1)

      ! invoke the combined transformation
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
      CALL fft_gpu_cf_c(c_loc(ptr_pwin), c_loc(ptr_pwout), npts)
#else
      CPABORT("Compiled without pw offloading")
#endif
      CALL timestop(handle)
   END SUBROUTINE fft_gpu_cf

! **************************************************************************************************
!> \brief perform a parallel 1D-FFT followed by a complex_to_real copy on the gpu
!> \param pwbuf ...
!> \param pw2 ...
!> \author Andreas Gloess
! **************************************************************************************************
   SUBROUTINE fft_gpu_fc(pwbuf, pw2)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         TARGET                                          :: pwbuf
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: pw2

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fft_gpu_fc'

      COMPLEX(KIND=dp), POINTER                          :: ptr_pwin
      INTEGER                                            :: handle, l1, l2, l3
      INTEGER, DIMENSION(:), POINTER                     :: npts
      REAL(KIND=dp), POINTER                             :: ptr_pwout
      INTERFACE
         SUBROUTINE fft_gpu_fc_c(zin, dout, npts) BIND(C, name="fft_gpu_fc")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: zin
            TYPE(C_PTR), VALUE                           :: dout
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts
         END SUBROUTINE fft_gpu_fc_c
      END INTERFACE

      CALL timeset(routineN, handle)

      npts => pw2%pw_grid%npts_local
      l1 = LBOUND(pw2%array, 1)
      l2 = LBOUND(pw2%array, 2)
      l3 = LBOUND(pw2%array, 3)

      ! pointers to data arrays
      ptr_pwin => pwbuf(1, 1)
      ptr_pwout => pw2%array(l1, l2, l3)

      ! invoke the combined transformation
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
      CALL fft_gpu_fc_c(c_loc(ptr_pwin), c_loc(ptr_pwout), npts)
#else
      CPABORT("Compiled without pw offloading")
#endif

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_fc

! **************************************************************************************************
!> \brief perform a parallel 1D-FFT on the gpu
!> \param pwbuf1 ...
!> \param pwbuf2 ...
!> \param dir ...
!> \param n ...
!> \param m ...
!> \author Andreas Gloess
! **************************************************************************************************
   SUBROUTINE fft_gpu_1d_local(pwbuf1, pwbuf2, dir, n, m)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         TARGET                                          :: pwbuf1
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         TARGET                                          :: pwbuf2
      INTEGER, INTENT(IN)                                :: dir, n, m

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fft_gpu_1d_local'

      COMPLEX(KIND=dp), POINTER                          :: ptr_pwin, ptr_pwout
      INTEGER                                            :: handle, ldx_in, ldx_out
      LOGICAL                                            :: transpose_in, transpose_out
      INTERFACE
         SUBROUTINE fft_gpu_f_c(zin, zout, dir, n, m, transpose_in, transpose_out, ldx_in, ldx_out) &
            BIND(C, name="fft_gpu_1d_local")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: zin
            TYPE(C_PTR), VALUE                           :: zout
            LOGICAL(KIND=C_BOOL), INTENT(IN), VALUE      :: dir, transpose_in, transpose_out
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: n, m, ldx_in, ldx_out
         END SUBROUTINE fft_gpu_f_c
      END INTERFACE

      CALL timeset(routineN, handle)

      IF (n*m /= 0) THEN
         ! pointers to data arrays
         ptr_pwin => pwbuf1(1, 1)
         ptr_pwout => pwbuf2(1, 1)

         IF (dir > 0) THEN
            transpose_in = .TRUE.
            transpose_out = .FALSE.
            ldx_in = m
            ldx_out = n
         ELSE
            transpose_in = .FALSE.
            transpose_out = .TRUE.
            ldx_in = n
            ldx_out = m
         END IF

         ! invoke the combined transformation
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
         CALL fft_gpu_f_c(c_loc(ptr_pwin), c_loc(ptr_pwout), LOGICAL(dir > 0, C_BOOL), &
                          INT(n, C_INT), INT(m, C_INT), LOGICAL(transpose_in, C_BOOL), &
                          LOGICAL(transpose_out, C_BOOL), INT(ldx_in, C_INT), INT(ldx_out, C_INT))
#else
         MARK_USED(dir)
         CPABORT("Compiled without pw offloading")
#endif
      END IF

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_1d_local
! **************************************************************************************************
!> \brief perform a parallel 1D-FFT followed by a gather on the gpu
!> \param pwbuf ...
!> \param pw2 ...
!> \param scale ...
!> \author Andreas Gloess
! **************************************************************************************************
   SUBROUTINE fft_gpu_fg(pwbuf, pw2, scale)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         TARGET                                          :: pwbuf
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: pw2
      REAL(KIND=dp), INTENT(IN)                          :: scale

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fft_gpu_fg'

      COMPLEX(KIND=dp), POINTER                          :: ptr_pwin, ptr_pwout
      INTEGER                                            :: handle, mg, mmax, ngpts
      INTEGER, DIMENSION(:), POINTER                     :: npts
      INTEGER, POINTER                                   :: ptr_ghatmap
      INTERFACE
         SUBROUTINE fft_gpu_fg_c(zin, zout, ghatmap, npts, mmax, ngpts, scale) BIND(C, name="fft_gpu_fg")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: zin
            TYPE(C_PTR), VALUE                           :: zout
            TYPE(C_PTR), INTENT(IN), VALUE               :: ghatmap
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: mmax, ngpts
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: scale

         END SUBROUTINE fft_gpu_fg_c
      END INTERFACE

      CALL timeset(routineN, handle)

      ngpts = SIZE(pw2%pw_grid%gsq)
      npts => pw2%pw_grid%npts

      IF ((npts(1) /= 0) .AND. (ngpts /= 0)) THEN
         mg = SIZE(pw2%pw_grid%grays, 2)
         mmax = MAX(mg, 1)

         ! pointers to data arrays
         ptr_pwin => pwbuf(1, 1)
         ptr_pwout => pw2%array(1)

         ! pointer to map array
         ptr_ghatmap => pw2%pw_grid%g_hatmap(1, 1)

         ! invoke the combined transformation
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
         CALL fft_gpu_fg_c(c_loc(ptr_pwin), c_loc(ptr_pwout), c_loc(ptr_ghatmap), npts, mmax, ngpts, scale)
#else
         MARK_USED(scale)
         CPABORT("Compiled without pw offloading")
#endif
      END IF

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_fg

! **************************************************************************************************
!> \brief perform a parallel scatter followed by a 1D-FFT on the gpu
!> \param pw1 ...
!> \param pwbuf ...
!> \param scale ...
!> \author Andreas Gloess
! **************************************************************************************************
   SUBROUTINE fft_gpu_sf(pw1, pwbuf, scale)
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: pw1
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         TARGET                                          :: pwbuf
      REAL(KIND=dp), INTENT(IN)                          :: scale

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fft_gpu_sf'

      COMPLEX(KIND=dp), POINTER                          :: ptr_pwin, ptr_pwout
      INTEGER                                            :: handle, mg, mmax, ngpts, nmaps
      INTEGER, DIMENSION(:), POINTER                     :: npts
      INTEGER, POINTER                                   :: ptr_ghatmap
      INTERFACE
         SUBROUTINE fft_gpu_sf_c(zin, zout, ghatmap, npts, mmax, ngpts, nmaps, scale) BIND(C, name="fft_gpu_sf")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: zin
            TYPE(C_PTR), VALUE                           :: zout
            TYPE(C_PTR), INTENT(IN), VALUE               :: ghatmap
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: mmax, ngpts, nmaps
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: scale

         END SUBROUTINE fft_gpu_sf_c
      END INTERFACE

      CALL timeset(routineN, handle)

      ngpts = SIZE(pw1%pw_grid%gsq)
      npts => pw1%pw_grid%npts

      IF ((npts(1) /= 0) .AND. (ngpts /= 0)) THEN
         mg = SIZE(pw1%pw_grid%grays, 2)
         mmax = MAX(mg, 1)

         ! pointers to data arrays
         ptr_pwin => pw1%array(1)
         ptr_pwout => pwbuf(1, 1)

         ! pointer to map array
         nmaps = SIZE(pw1%pw_grid%g_hatmap, 2)
         ptr_ghatmap => pw1%pw_grid%g_hatmap(1, 1)

         ! invoke the combined transformation
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
         CALL fft_gpu_sf_c(c_loc(ptr_pwin), c_loc(ptr_pwout), c_loc(ptr_ghatmap), npts, mmax, ngpts, nmaps, scale)
#else
         MARK_USED(scale)
         CPABORT("Compiled without pw offloading")
#endif
      END IF

      CALL timestop(handle)
   END SUBROUTINE fft_gpu_sf

! **************************************************************************************************
!> \brief GPU-resident xc_pw_divergence for 1D slab distributed grids (tf_type=200)
!> \param pw_to_deriv ...
!> \param vxc_g ...
!> \param out_r ...
!> \return ...
! **************************************************************************************************
   FUNCTION fft_gpu_xc_pw_divergence_ps(pw_to_deriv, vxc_g, out_r) RESULT(handled)
      TYPE(pw_r3d_rs_type), DIMENSION(3), INTENT(IN)     :: pw_to_deriv
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: vxc_g
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: out_r
      LOGICAL                                            :: handled

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fft_gpu_xc_pw_divergence_ps'

      INTEGER                                            :: g_pos, handle, ip, ix, l1, l2, l3, mg, &
                                                            mmax, mpr, ngpts_gs, nm, nmaps, nr, &
                                                            numtask, nx_loc
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: b_rcount, b_rdispl, b_scount, b_sdispl, &
                                                            f_rcount, f_rdispl, f_scount, &
                                                            f_sdispl, p2p
      INTEGER, DIMENSION(2)                              :: r_dim
      INTEGER, DIMENSION(:), POINTER                     :: n, nloc, nyzray
      INTEGER, DIMENSION(:, :, :, :), POINTER            :: bo
      INTEGER, POINTER                                   :: ptr_ghatmap, ptr_nray, ptr_yzp
      REAL(KIND=dp)                                      :: fwd_scale
      REAL(KIND=dp), POINTER                             :: ptr_d0, ptr_d1, ptr_d2, ptr_dout, &
                                                            ptr_gvec
      TYPE(mp_cart_type)                                 :: rs_group
      INTERFACE
         SUBROUTINE fft_gpu_xc_pw_divergence_200_c(din0, din1, din2, dout, g_vec, ghatmap, &
                                                   npts_loc, npts_glob, mmax, ngpts, nmaps, fwd_scale, &
                                                   yzp, nray, nm, np, f_scount, f_sdispl, f_rcount, f_rdispl, &
                                                   b_scount, b_sdispl, b_rcount, b_rdispl, fcomm) &
            BIND(C, name="fft_gpu_xc_pw_divergence_200_c")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: din0, din1, din2, g_vec, ghatmap, yzp, nray
            TYPE(C_PTR), VALUE                           :: dout
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts_loc, npts_glob, f_scount, f_sdispl, &
                                                            f_rcount, f_rdispl, b_scount, b_sdispl, &
                                                            b_rcount, b_rdispl
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: mmax, ngpts, nmaps, nm, np, fcomm
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: fwd_scale
         END SUBROUTINE fft_gpu_xc_pw_divergence_200_c
      END INTERFACE

      handled = .FALSE.
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel)
      IF (.NOT. pw_to_deriv(1)%pw_grid%para%ray_distribution) RETURN
      rs_group = pw_to_deriv(1)%pw_grid%para%group
      r_dim = rs_group%num_pe_cart
      IF (r_dim(2) /= 1) RETURN

      CALL timeset(routineN, handle)
      n => pw_to_deriv(1)%pw_grid%npts
      nloc => pw_to_deriv(1)%pw_grid%npts_local
      nyzray => pw_to_deriv(1)%pw_grid%para%nyzray
      bo => pw_to_deriv(1)%pw_grid%para%bo
      g_pos = rs_group%mepos
      numtask = rs_group%num_pe
      mg = SIZE(pw_to_deriv(1)%pw_grid%grays, 2)
      mmax = MAX(mg, 1)
      fwd_scale = 1.0_dp/REAL(pw_to_deriv(1)%pw_grid%ngpts, KIND=dp)

      ALLOCATE (p2p(0:numtask - 1))
      CALL rs_group%rank_compare(rs_group, p2p)
      ALLOCATE (f_scount(0:numtask - 1), f_sdispl(0:numtask - 1), f_rcount(0:numtask - 1), f_rdispl(0:numtask - 1))
      ALLOCATE (b_scount(0:numtask - 1), b_sdispl(0:numtask - 1), b_rcount(0:numtask - 1), b_rdispl(0:numtask - 1))
      mpr = p2p(g_pos)
      nm = MAXVAL(nyzray(0:numtask - 1))
      nr = nyzray(g_pos)
      nx_loc = bo(2, 1, mpr, 2) - bo(1, 1, mpr, 2) + 1
      DO ip = 0, numtask - 1
         ix = p2p(ip)
         f_scount(ip) = nyzray(ip)*nx_loc
         f_sdispl(ip) = nm*nx_loc*ip
         f_rcount(ip) = nr*(bo(2, 1, ix, 2) - bo(1, 1, ix, 2) + 1)
         f_rdispl(ip) = nr*(bo(1, 1, ix, 2) - 1)
         b_scount(ip) = f_rcount(ip)
         b_sdispl(ip) = f_rdispl(ip)
         b_rcount(ip) = f_scount(ip)
         b_rdispl(ip) = f_sdispl(ip)
      END DO

      l1 = LBOUND(pw_to_deriv(1)%array, 1)
      l2 = LBOUND(pw_to_deriv(1)%array, 2)
      l3 = LBOUND(pw_to_deriv(1)%array, 3)
      ptr_d0 => pw_to_deriv(1)%array(l1, l2, l3)
      ptr_d1 => pw_to_deriv(2)%array(l1, l2, l3)
      ptr_d2 => pw_to_deriv(3)%array(l1, l2, l3)
      ptr_dout => out_r%array(LBOUND(out_r%array, 1), LBOUND(out_r%array, 2), LBOUND(out_r%array, 3))
      ngpts_gs = SIZE(vxc_g%pw_grid%gsq)
      nmaps = SIZE(vxc_g%pw_grid%g_hatmap, 2)
      ptr_gvec => vxc_g%pw_grid%g(1, 1)
      ptr_ghatmap => vxc_g%pw_grid%g_hatmap(1, 1)
      ptr_yzp => pw_to_deriv(1)%pw_grid%para%yzp(1, 1, 0)
      ptr_nray => nyzray(0)

      CALL fft_gpu_xc_pw_divergence_200_c(c_loc(ptr_d0), c_loc(ptr_d1), c_loc(ptr_d2), c_loc(ptr_dout), &
                                          c_loc(ptr_gvec), c_loc(ptr_ghatmap), nloc, n, mmax, ngpts_gs, &
                                          nmaps, fwd_scale, c_loc(ptr_yzp), c_loc(ptr_nray), nm, numtask, &
                                          f_scount, f_sdispl, f_rcount, f_rdispl, &
                                          b_scount, b_sdispl, b_rcount, b_rdispl, rs_group%get_handle())

      DEALLOCATE (p2p, f_scount, f_sdispl, f_rcount, f_rdispl, b_scount, b_sdispl, b_rcount, b_rdispl)
      handled = .TRUE.
      CALL timestop(handle)
#else
      MARK_USED(pw_to_deriv)
      MARK_USED(vxc_g)
      MARK_USED(out_r)
#endif
   END FUNCTION fft_gpu_xc_pw_divergence_ps

! **************************************************************************************************
!> \brief GPU-resident xc_pw_gradient for 1D slab distributed grids (tf_type=200)
!> \param pw_g ...
!> \param gradient ...
!> \return ...
! **************************************************************************************************
   FUNCTION fft_gpu_xc_pw_gradient_ps(pw_g, gradient) RESULT(handled)
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: pw_g
      TYPE(pw_r3d_rs_type), DIMENSION(3), INTENT(INOUT)  :: gradient
      LOGICAL                                            :: handled

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fft_gpu_xc_pw_gradient_ps'

      COMPLEX(KIND=dp), POINTER                          :: ptr_zin
      INTEGER                                            :: g_pos, handle, ip, ix, l1, l2, l3, mg, &
                                                            mmax, mpr, ngpts_gs, nm, nmaps, nr, &
                                                            numtask, nx_loc
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: b_rcount, b_rdispl, b_scount, b_sdispl, &
                                                            p2p
      INTEGER, DIMENSION(2)                              :: r_dim
      INTEGER, DIMENSION(:), POINTER                     :: n, nloc, nyzray
      INTEGER, DIMENSION(:, :, :, :), POINTER            :: bo
      INTEGER, POINTER                                   :: ptr_ghatmap, ptr_nray, ptr_yzp
      REAL(KIND=dp), POINTER                             :: ptr_d0, ptr_d1, ptr_d2, ptr_gvec
      TYPE(mp_cart_type)                                 :: rs_group
      INTERFACE
         SUBROUTINE fft_gpu_xc_pw_gradient_200_c(zin, dout0, dout1, dout2, g_vec, ghatmap, &
                                                 npts_loc, npts_glob, mmax, ngpts, nmaps, &
                                                 yzp, nray, nm, np, b_scount, b_sdispl, &
                                                 b_rcount, b_rdispl, fcomm) &
            BIND(C, name="fft_gpu_xc_pw_gradient_200_c")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: zin, g_vec, ghatmap, yzp, nray
            TYPE(C_PTR), VALUE                           :: dout0, dout1, dout2
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: npts_loc, npts_glob, b_scount, b_sdispl, &
                                                            b_rcount, b_rdispl
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: mmax, ngpts, nmaps, nm, np, fcomm
         END SUBROUTINE fft_gpu_xc_pw_gradient_200_c
      END INTERFACE

      handled = .FALSE.
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel)
      IF (.NOT. pw_g%pw_grid%para%ray_distribution) RETURN
      rs_group = pw_g%pw_grid%para%group
      r_dim = rs_group%num_pe_cart
      IF (r_dim(2) /= 1) RETURN

      CALL timeset(routineN, handle)
      n => pw_g%pw_grid%npts
      nloc => pw_g%pw_grid%npts_local
      nyzray => pw_g%pw_grid%para%nyzray
      bo => pw_g%pw_grid%para%bo
      g_pos = rs_group%mepos
      numtask = rs_group%num_pe
      mg = SIZE(pw_g%pw_grid%grays, 2)
      mmax = MAX(mg, 1)

      ALLOCATE (p2p(0:numtask - 1))
      CALL rs_group%rank_compare(rs_group, p2p)
      ALLOCATE (b_scount(0:numtask - 1), b_sdispl(0:numtask - 1), b_rcount(0:numtask - 1), b_rdispl(0:numtask - 1))
      mpr = p2p(g_pos)
      nm = MAXVAL(nyzray(0:numtask - 1))
      nr = nyzray(g_pos)
      nx_loc = bo(2, 1, mpr, 2) - bo(1, 1, mpr, 2) + 1
      DO ip = 0, numtask - 1
         ix = p2p(ip)
         b_scount(ip) = nr*(bo(2, 1, ix, 2) - bo(1, 1, ix, 2) + 1)
         b_sdispl(ip) = nr*(bo(1, 1, ix, 2) - 1)
         b_rcount(ip) = nyzray(ip)*nx_loc
         b_rdispl(ip) = nm*nx_loc*ip
      END DO

      l1 = LBOUND(gradient(1)%array, 1)
      l2 = LBOUND(gradient(1)%array, 2)
      l3 = LBOUND(gradient(1)%array, 3)
      ptr_zin => pw_g%array(1)
      ptr_d0 => gradient(1)%array(l1, l2, l3)
      ptr_d1 => gradient(2)%array(l1, l2, l3)
      ptr_d2 => gradient(3)%array(l1, l2, l3)
      ngpts_gs = SIZE(pw_g%pw_grid%gsq)
      nmaps = SIZE(pw_g%pw_grid%g_hatmap, 2)
      ptr_gvec => pw_g%pw_grid%g(1, 1)
      ptr_ghatmap => pw_g%pw_grid%g_hatmap(1, 1)
      ptr_yzp => pw_g%pw_grid%para%yzp(1, 1, 0)
      ptr_nray => nyzray(0)

      CALL fft_gpu_xc_pw_gradient_200_c(c_loc(ptr_zin), c_loc(ptr_d0), c_loc(ptr_d1), c_loc(ptr_d2), &
                                        c_loc(ptr_gvec), c_loc(ptr_ghatmap), nloc, n, mmax, ngpts_gs, &
                                        nmaps, c_loc(ptr_yzp), c_loc(ptr_nray), nm, numtask, &
                                        b_scount, b_sdispl, b_rcount, b_rdispl, rs_group%get_handle())

      DEALLOCATE (p2p, b_scount, b_sdispl, b_rcount, b_rdispl)
      handled = .TRUE.
      CALL timestop(handle)
#else
      MARK_USED(pw_g)
      MARK_USED(gradient)
#endif
   END FUNCTION fft_gpu_xc_pw_gradient_ps

! **************************************************************************************************
!> \brief GPU-resident fused LDA/GGA/MGGA XC pipeline for RKS ray-distributed grids.
!> \param rho_r ...
!> \param rho_g ...
!> \param has_rho_g ...
!> \param tau_r ...
!> \param has_tau ...
!> \param vxc_rho ...
!> \param vxc_tau ...
!> \param exc_local ...
!> \param compute_virial ...
!> \param virial6_local ...
!> \param nfuncs ...
!> \param func_ids ...
!> \param func_fams ...
!> \param func_scales ...
!> \param has_grad ...
!> \param rho_cutoff ...
!> \param drho_cutoff ...
!> \param tau_cutoff ...
!> \return ...
! **************************************************************************************************
   FUNCTION fft_gpu_xc_mgga_fused_ps(rho_r, rho_g, has_rho_g, tau_r, has_tau, &
                                     vxc_rho, vxc_tau, exc_local, compute_virial, virial6_local, &
                                     nfuncs, func_ids, func_fams, func_scales, &
                                     has_grad, rho_cutoff, drho_cutoff, tau_cutoff) RESULT(handled)
      TYPE(pw_r3d_rs_type), INTENT(IN), TARGET           :: rho_r
      TYPE(pw_c1d_gs_type), INTENT(IN), TARGET           :: rho_g
      LOGICAL, INTENT(IN)                                :: has_rho_g
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL, TARGET :: tau_r
      LOGICAL, INTENT(IN)                                :: has_tau
      TYPE(pw_r3d_rs_type), INTENT(INOUT), TARGET        :: vxc_rho
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL, &
         TARGET                                          :: vxc_tau
      REAL(KIND=dp), INTENT(OUT)                         :: exc_local
      LOGICAL, INTENT(IN)                                :: compute_virial
      REAL(KIND=dp), DIMENSION(6), INTENT(OUT)           :: virial6_local
      INTEGER, INTENT(IN)                                :: nfuncs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: func_ids, func_fams
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: func_scales
      LOGICAL, INTENT(IN)                                :: has_grad
      REAL(KIND=dp), INTENT(IN)                          :: rho_cutoff, drho_cutoff, tau_cutoff
      LOGICAL                                            :: handled

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fft_gpu_xc_mgga_fused_ps'

      COMPLEX(KIND=dp), POINTER                          :: ptr_rhog
      INTEGER                                            :: g_pos, handle, ip, ix, l1, l2, l3, mg, &
                                                            mmax, mpr, ngpts_gs, nm, nmaps, nr, &
                                                            numtask, nx_loc
      INTEGER(KIND=C_INT), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: c_fams, c_ids
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: b_rcount, b_rdispl, b_scount, b_sdispl, &
                                                            f_rcount, f_rdispl, f_scount, &
                                                            f_sdispl, p2p
      INTEGER, DIMENSION(2)                              :: r_dim
      INTEGER, DIMENSION(:), POINTER                     :: n, nloc, nyzray
      INTEGER, DIMENSION(:, :, :, :), POINTER            :: bo
      INTEGER, POINTER                                   :: ptr_ghatmap, ptr_nray, ptr_yzp
      REAL(KIND=C_DOUBLE), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: c_scales
      REAL(KIND=dp)                                      :: scale_fwd
      REAL(KIND=dp), POINTER                             :: ptr_gvec, ptr_rho, ptr_tau, ptr_vrho, &
                                                            ptr_vtau
      TYPE(C_PTR)                                        :: c_ghatmap, c_gvec, c_nray, c_rho, &
                                                            c_rhog, c_tau, c_vrho, c_vtau, c_yzp
      TYPE(mp_cart_type)                                 :: rs_group
      INTERFACE
         SUBROUTINE fft_gpu_xc_mgga_fused_200_c(rho_r, rho_g, tau_r, vxc_rho_out, vxc_tau_out, &
                                                exc_local_out, compute_virial, virial6_out, &
                                                nfuncs, func_ids, func_fams, &
                                                func_scales, has_grad, has_tau, rho_cutoff, &
                                                drho_cutoff, tau_cutoff, scale_fwd, npts_loc, &
                                                npts_glob, nm, mmax, np, ngpts, nmaps, ghatmap, &
                                                g_vec, yzp, nray, f_scount, f_sdispl, f_rcount, &
                                                f_rdispl, b_scount, b_sdispl, b_rcount, b_rdispl, &
                                                fcomm) &
            BIND(C, name="fft_gpu_xc_mgga_fused_200_c")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: rho_r, rho_g, tau_r, ghatmap, g_vec, &
                                                            yzp, nray
            TYPE(C_PTR), VALUE                           :: vxc_rho_out, vxc_tau_out
            REAL(KIND=C_DOUBLE), INTENT(OUT)             :: exc_local_out
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: compute_virial
            REAL(KIND=C_DOUBLE), DIMENSION(6), INTENT(OUT) :: virial6_out
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: nfuncs, has_grad, has_tau, nm, mmax, &
                                                            np, ngpts, nmaps, fcomm
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: func_ids, func_fams, npts_loc, &
                                                            npts_glob, f_scount, f_sdispl, &
                                                            f_rcount, f_rdispl, b_scount, &
                                                            b_sdispl, b_rcount, b_rdispl
            REAL(KIND=C_DOUBLE), DIMENSION(*), INTENT(IN):: func_scales
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: rho_cutoff, drho_cutoff, tau_cutoff, &
                                                            scale_fwd
         END SUBROUTINE fft_gpu_xc_mgga_fused_200_c
      END INTERFACE

      handled = .FALSE.
      exc_local = 0.0_dp
      virial6_local = 0.0_dp
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel) && defined(__LIBXC) && !defined(__NO_OFFLOAD_LIBXC)
      IF (.NOT. rho_r%pw_grid%para%ray_distribution) RETURN
      rs_group = rho_r%pw_grid%para%group
      r_dim = rs_group%num_pe_cart
      IF (r_dim(2) /= 1) RETURN

      CALL timeset(routineN, handle)
      n => rho_r%pw_grid%npts
      nloc => rho_r%pw_grid%npts_local
      nyzray => rho_r%pw_grid%para%nyzray
      bo => rho_r%pw_grid%para%bo
      g_pos = rs_group%mepos
      numtask = rs_group%num_pe
      mg = SIZE(rho_r%pw_grid%grays, 2)
      mmax = MAX(mg, 1)

      ALLOCATE (p2p(0:numtask - 1))
      CALL rs_group%rank_compare(rs_group, p2p)
      ALLOCATE (f_scount(0:numtask - 1), f_sdispl(0:numtask - 1), f_rcount(0:numtask - 1), f_rdispl(0:numtask - 1))
      ALLOCATE (b_scount(0:numtask - 1), b_sdispl(0:numtask - 1), b_rcount(0:numtask - 1), b_rdispl(0:numtask - 1))
      mpr = p2p(g_pos)
      nm = MAXVAL(nyzray(0:numtask - 1))
      nr = nyzray(g_pos)
      nx_loc = bo(2, 1, mpr, 2) - bo(1, 1, mpr, 2) + 1
      DO ip = 0, numtask - 1
         ix = p2p(ip)
         f_scount(ip) = nyzray(ip)*nx_loc
         f_sdispl(ip) = nm*nx_loc*ip
         f_rcount(ip) = nr*(bo(2, 1, ix, 2) - bo(1, 1, ix, 2) + 1)
         f_rdispl(ip) = nr*(bo(1, 1, ix, 2) - 1)
         b_scount(ip) = f_rcount(ip)
         b_sdispl(ip) = f_rdispl(ip)
         b_rcount(ip) = f_scount(ip)
         b_rdispl(ip) = f_sdispl(ip)
      END DO

      IF (SIZE(rho_r%array) > 0) THEN
         l1 = LBOUND(rho_r%array, 1)
         l2 = LBOUND(rho_r%array, 2)
         l3 = LBOUND(rho_r%array, 3)
         ptr_rho => rho_r%array(l1, l2, l3)
         ptr_vrho => vxc_rho%array(l1, l2, l3)
         c_rho = c_loc(ptr_rho)
         c_vrho = c_loc(ptr_vrho)
         IF (has_tau) THEN
            ptr_tau => tau_r%array(l1, l2, l3)
            ptr_vtau => vxc_tau%array(l1, l2, l3)
            c_tau = c_loc(ptr_tau)
            c_vtau = c_loc(ptr_vtau)
         ELSE
            c_tau = C_NULL_PTR
            c_vtau = C_NULL_PTR
         END IF
      ELSE
         c_rho = C_NULL_PTR
         c_vrho = C_NULL_PTR
         c_tau = C_NULL_PTR
         c_vtau = C_NULL_PTR
      END IF

      ngpts_gs = SIZE(rho_r%pw_grid%gsq)
      nmaps = SIZE(rho_r%pw_grid%g_hatmap, 2)
      IF (has_rho_g .AND. ngpts_gs > 0) THEN
         ptr_rhog => rho_g%array(1)
         c_rhog = c_loc(ptr_rhog)
         ptr_gvec => rho_r%pw_grid%g(1, 1)
         c_gvec = c_loc(ptr_gvec)
         ptr_ghatmap => rho_r%pw_grid%g_hatmap(1, 1)
         c_ghatmap = c_loc(ptr_ghatmap)
      ELSE
         c_rhog = C_NULL_PTR
         c_gvec = C_NULL_PTR
         c_ghatmap = C_NULL_PTR
      END IF

      ptr_yzp => rho_r%pw_grid%para%yzp(1, 1, 0)
      ptr_nray => nyzray(0)
      c_yzp = c_loc(ptr_yzp)
      c_nray = c_loc(ptr_nray)

      ALLOCATE (c_ids(nfuncs), c_fams(nfuncs), c_scales(nfuncs))
      c_ids(:) = INT(func_ids(1:nfuncs), KIND=C_INT)
      c_fams(:) = INT(func_fams(1:nfuncs), KIND=C_INT)
      c_scales(:) = REAL(func_scales(1:nfuncs), KIND=C_DOUBLE)
      scale_fwd = 1.0_dp/(REAL(n(1), dp)*REAL(n(2), dp)*REAL(n(3), dp))

      CALL fft_gpu_xc_mgga_fused_200_c(c_rho, c_rhog, c_tau, c_vrho, c_vtau, exc_local, &
                                       MERGE(1_C_INT, 0_C_INT, compute_virial), virial6_local, &
                                       INT(nfuncs, C_INT), c_ids, c_fams, c_scales, &
                                       MERGE(1_C_INT, 0_C_INT, has_grad), &
                                       MERGE(1_C_INT, 0_C_INT, has_tau), &
                                       REAL(rho_cutoff, C_DOUBLE), &
                                       REAL(drho_cutoff, C_DOUBLE), &
                                       REAL(tau_cutoff, C_DOUBLE), &
                                       REAL(scale_fwd, C_DOUBLE), &
                                       nloc, n, INT(nm, C_INT), INT(mmax, C_INT), &
                                       INT(numtask, C_INT), INT(ngpts_gs, C_INT), &
                                       INT(nmaps, C_INT), c_ghatmap, c_gvec, c_yzp, c_nray, &
                                       f_scount, f_sdispl, f_rcount, f_rdispl, &
                                       b_scount, b_sdispl, b_rcount, b_rdispl, &
                                       rs_group%get_handle())

      DEALLOCATE (p2p, f_scount, f_sdispl, f_rcount, f_rdispl, &
                  b_scount, b_sdispl, b_rcount, b_rdispl, c_ids, c_fams, c_scales)
      handled = .TRUE.
      CALL timestop(handle)
#else
      MARK_USED(rho_r)
      MARK_USED(rho_g)
      MARK_USED(has_rho_g)
      MARK_USED(tau_r)
      MARK_USED(has_tau)
      MARK_USED(vxc_rho)
      MARK_USED(vxc_tau)
      MARK_USED(nfuncs)
      MARK_USED(func_ids)
      MARK_USED(func_fams)
      MARK_USED(func_scales)
      MARK_USED(has_grad)
      MARK_USED(rho_cutoff)
      MARK_USED(drho_cutoff)
      MARK_USED(tau_cutoff)
#endif
   END FUNCTION fft_gpu_xc_mgga_fused_ps

! **************************************************************************************************
!> \brief GPU-resident fused LDA/GGA/MGGA XC pipeline with G-space I/O (zero fine-grid PCIe bounce).
!> \param fine_grid ...
!> \param rho_g ...
!> \param tau_g ...
!> \param has_tau ...
!> \param vxc_rho_g ...
!> \param vxc_tau_g ...
!> \param exc_local ...
!> \param compute_virial ...
!> \param virial6_local ...
!> \param ng_coarse ...
!> \param gidx_ptr ...
!> \param nfuncs ...
!> \param func_ids ...
!> \param func_fams ...
!> \param func_scales ...
!> \param has_grad ...
!> \param rho_cutoff ...
!> \param drho_cutoff ...
!> \param tau_cutoff ...
!> \return ...
! **************************************************************************************************
   FUNCTION fft_gpu_xc_mgga_fused_gspace_ps(fine_grid, rho_g, tau_g, has_tau, &
                                            vxc_rho_g, vxc_tau_g, exc_local, &
                                            compute_virial, virial6_local, &
                                            ng_coarse, gidx_ptr, &
                                            nfuncs, func_ids, func_fams, func_scales, &
                                            has_grad, rho_cutoff, drho_cutoff, tau_cutoff) RESULT(handled)
      TYPE(pw_grid_type), INTENT(IN), TARGET             :: fine_grid
      TYPE(pw_c1d_gs_type), INTENT(IN), TARGET           :: rho_g
      TYPE(pw_c1d_gs_type), INTENT(IN), OPTIONAL, TARGET :: tau_g
      LOGICAL, INTENT(IN)                                :: has_tau
      TYPE(pw_c1d_gs_type), INTENT(INOUT), TARGET        :: vxc_rho_g
      TYPE(pw_c1d_gs_type), INTENT(INOUT), OPTIONAL, &
         TARGET                                          :: vxc_tau_g
      REAL(KIND=dp), INTENT(OUT)                         :: exc_local
      LOGICAL, INTENT(IN)                                :: compute_virial
      REAL(KIND=dp), DIMENSION(6), INTENT(OUT)           :: virial6_local
      INTEGER, INTENT(IN)                                :: ng_coarse
      INTEGER, DIMENSION(:), POINTER                     :: gidx_ptr
      INTEGER, INTENT(IN)                                :: nfuncs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: func_ids, func_fams
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: func_scales
      LOGICAL, INTENT(IN)                                :: has_grad
      REAL(KIND=dp), INTENT(IN)                          :: rho_cutoff, drho_cutoff, tau_cutoff
      LOGICAL                                            :: handled

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fft_gpu_xc_mgga_fused_gspace_ps'

      COMPLEX(KIND=dp), POINTER                          :: ptr_rhog, ptr_taug, ptr_vrhog, ptr_vtaug
      INTEGER                                            :: g_pos, handle, ip, ix, mg, mmax, mpr, &
                                                            ngpts_gs, nm, nmaps, nr, numtask, &
                                                            nx_loc
      INTEGER(KIND=C_INT), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: c_fams, c_ids
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: b_rcount, b_rdispl, b_scount, b_sdispl, &
                                                            f_rcount, f_rdispl, f_scount, &
                                                            f_sdispl, p2p
      INTEGER, DIMENSION(2)                              :: r_dim
      INTEGER, DIMENSION(:), POINTER                     :: n, nloc, nyzray
      INTEGER, DIMENSION(:, :, :, :), POINTER            :: bo
      INTEGER, POINTER                                   :: ptr_ghatmap, ptr_gidx, ptr_nray, ptr_yzp
      REAL(KIND=C_DOUBLE), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: c_scales
      REAL(KIND=dp)                                      :: scale_fwd
      REAL(KIND=dp), POINTER                             :: ptr_gvec
      TYPE(C_PTR)                                        :: c_ghatmap, c_gidx, c_gvec, c_nray, &
                                                            c_rhog, c_taug, c_vrhog, c_vtaug, c_yzp
      TYPE(mp_cart_type)                                 :: rs_group
      INTERFACE
         SUBROUTINE fft_gpu_xc_mgga_fused_gspace_200_c(rho_g, tau_g, vxc_rho_g_out, vxc_tau_g_out, &
                                                       exc_local_out, compute_virial, virial6_out, &
                                                       ng_coarse, gidx, nfuncs, func_ids, func_fams, &
                                                       func_scales, has_grad, has_tau, rho_cutoff, &
                                                       drho_cutoff, tau_cutoff, scale_fwd, npts_loc, &
                                                       npts_glob, nm, mmax, np, ngpts, nmaps, ghatmap, &
                                                       g_vec, yzp, nray, f_scount, f_sdispl, f_rcount, &
                                                       f_rdispl, b_scount, b_sdispl, b_rcount, b_rdispl, &
                                                       fcomm) &
            BIND(C, name="fft_gpu_xc_mgga_fused_gspace_200_c")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: rho_g, tau_g, gidx, ghatmap, g_vec, &
                                                            yzp, nray
            TYPE(C_PTR), VALUE                           :: vxc_rho_g_out, vxc_tau_g_out
            REAL(KIND=C_DOUBLE), INTENT(OUT)             :: exc_local_out
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: compute_virial, ng_coarse
            REAL(KIND=C_DOUBLE), DIMENSION(6), INTENT(OUT) :: virial6_out
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: nfuncs, has_grad, has_tau, nm, mmax, &
                                                            np, ngpts, nmaps, fcomm
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: func_ids, func_fams, npts_loc, &
                                                            npts_glob, f_scount, f_sdispl, &
                                                            f_rcount, f_rdispl, b_scount, &
                                                            b_sdispl, b_rcount, b_rdispl
            REAL(KIND=C_DOUBLE), DIMENSION(*), INTENT(IN):: func_scales
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: rho_cutoff, drho_cutoff, tau_cutoff, &
                                                            scale_fwd
         END SUBROUTINE fft_gpu_xc_mgga_fused_gspace_200_c
      END INTERFACE

      handled = .FALSE.
      exc_local = 0.0_dp
      virial6_local = 0.0_dp
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel) && defined(__LIBXC) && !defined(__NO_OFFLOAD_LIBXC)
      IF (.NOT. fine_grid%para%ray_distribution) RETURN
      rs_group = fine_grid%para%group
      r_dim = rs_group%num_pe_cart
      IF (r_dim(2) /= 1) RETURN

      CALL timeset(routineN, handle)
      n => fine_grid%npts
      nloc => fine_grid%npts_local
      nyzray => fine_grid%para%nyzray
      bo => fine_grid%para%bo
      g_pos = rs_group%mepos
      numtask = rs_group%num_pe
      mg = SIZE(fine_grid%grays, 2)
      mmax = MAX(mg, 1)

      ALLOCATE (p2p(0:numtask - 1))
      CALL rs_group%rank_compare(rs_group, p2p)
      ALLOCATE (f_scount(0:numtask - 1), f_sdispl(0:numtask - 1), f_rcount(0:numtask - 1), f_rdispl(0:numtask - 1))
      ALLOCATE (b_scount(0:numtask - 1), b_sdispl(0:numtask - 1), b_rcount(0:numtask - 1), b_rdispl(0:numtask - 1))
      mpr = p2p(g_pos)
      nm = MAXVAL(nyzray(0:numtask - 1))
      nr = nyzray(g_pos)
      nx_loc = bo(2, 1, mpr, 2) - bo(1, 1, mpr, 2) + 1
      DO ip = 0, numtask - 1
         ix = p2p(ip)
         f_scount(ip) = nyzray(ip)*nx_loc
         f_sdispl(ip) = nm*nx_loc*ip
         f_rcount(ip) = nr*(bo(2, 1, ix, 2) - bo(1, 1, ix, 2) + 1)
         f_rdispl(ip) = nr*(bo(1, 1, ix, 2) - 1)
         b_scount(ip) = f_rcount(ip)
         b_sdispl(ip) = f_rdispl(ip)
         b_rcount(ip) = f_scount(ip)
         b_rdispl(ip) = f_sdispl(ip)
      END DO

      ngpts_gs = SIZE(fine_grid%gsq)
      nmaps = SIZE(fine_grid%g_hatmap, 2)
      IF (SIZE(rho_g%array) > 0) THEN
         ptr_rhog => rho_g%array(1)
         ptr_vrhog => vxc_rho_g%array(1)
         c_rhog = c_loc(ptr_rhog)
         c_vrhog = c_loc(ptr_vrhog)
         IF (has_tau) THEN
            ptr_taug => tau_g%array(1)
            ptr_vtaug => vxc_tau_g%array(1)
            c_taug = c_loc(ptr_taug)
            c_vtaug = c_loc(ptr_vtaug)
         ELSE
            c_taug = C_NULL_PTR
            c_vtaug = C_NULL_PTR
         END IF
      ELSE
         c_rhog = C_NULL_PTR
         c_vrhog = C_NULL_PTR
         c_taug = C_NULL_PTR
         c_vtaug = C_NULL_PTR
      END IF
      IF (ngpts_gs > 0) THEN
         ptr_gvec => fine_grid%g(1, 1)
         c_gvec = c_loc(ptr_gvec)
         ptr_ghatmap => fine_grid%g_hatmap(1, 1)
         c_ghatmap = c_loc(ptr_ghatmap)
      ELSE
         c_gvec = C_NULL_PTR
         c_ghatmap = C_NULL_PTR
      END IF
      IF (ng_coarse > 0 .AND. ASSOCIATED(gidx_ptr)) THEN
         ptr_gidx => gidx_ptr(1)
         c_gidx = c_loc(ptr_gidx)
      ELSE
         c_gidx = C_NULL_PTR
      END IF

      ptr_yzp => fine_grid%para%yzp(1, 1, 0)
      ptr_nray => nyzray(0)
      c_yzp = c_loc(ptr_yzp)
      c_nray = c_loc(ptr_nray)

      ALLOCATE (c_ids(nfuncs), c_fams(nfuncs), c_scales(nfuncs))
      c_ids(:) = INT(func_ids(1:nfuncs), KIND=C_INT)
      c_fams(:) = INT(func_fams(1:nfuncs), KIND=C_INT)
      c_scales(:) = REAL(func_scales(1:nfuncs), KIND=C_DOUBLE)
      scale_fwd = 1.0_dp/(REAL(n(1), dp)*REAL(n(2), dp)*REAL(n(3), dp))

      CALL fft_gpu_xc_mgga_fused_gspace_200_c(c_rhog, c_taug, c_vrhog, c_vtaug, exc_local, &
                                              MERGE(1_C_INT, 0_C_INT, compute_virial), virial6_local, &
                                              INT(ng_coarse, C_INT), c_gidx, &
                                              INT(nfuncs, C_INT), c_ids, c_fams, c_scales, &
                                              MERGE(1_C_INT, 0_C_INT, has_grad), &
                                              MERGE(1_C_INT, 0_C_INT, has_tau), &
                                              REAL(rho_cutoff, C_DOUBLE), &
                                              REAL(drho_cutoff, C_DOUBLE), &
                                              REAL(tau_cutoff, C_DOUBLE), &
                                              REAL(scale_fwd, C_DOUBLE), &
                                              nloc, n, INT(nm, C_INT), INT(mmax, C_INT), &
                                              INT(numtask, C_INT), INT(ngpts_gs, C_INT), &
                                              INT(nmaps, C_INT), c_ghatmap, c_gvec, c_yzp, c_nray, &
                                              f_scount, f_sdispl, f_rcount, f_rdispl, &
                                              b_scount, b_sdispl, b_rcount, b_rdispl, &
                                              rs_group%get_handle())

      DEALLOCATE (p2p, f_scount, f_sdispl, f_rcount, f_rdispl, &
                  b_scount, b_sdispl, b_rcount, b_rdispl, c_ids, c_fams, c_scales)
      handled = .TRUE.
      CALL timestop(handle)
#else
      MARK_USED(fine_grid)
      MARK_USED(rho_g)
      MARK_USED(tau_g)
      MARK_USED(has_tau)
      MARK_USED(vxc_rho_g)
      MARK_USED(vxc_tau_g)
      MARK_USED(compute_virial)
      MARK_USED(ng_coarse)
      MARK_USED(gidx_ptr)
      MARK_USED(nfuncs)
      MARK_USED(func_ids)
      MARK_USED(func_fams)
      MARK_USED(func_scales)
      MARK_USED(has_grad)
      MARK_USED(rho_cutoff)
      MARK_USED(drho_cutoff)
      MARK_USED(tau_cutoff)
#endif
   END FUNCTION fft_gpu_xc_mgga_fused_gspace_ps

! **************************************************************************************************
!> \brief GPU-resident fused UKS (nspins=2) LDA/GGA/MGGA XC pipeline with G-space I/O.
!> \param fine_grid ...
!> \param rhoa_g ...
!> \param rhob_g ...
!> \param taua_g ...
!> \param taub_g ...
!> \param has_tau ...
!> \param vxc_rhoa_g ...
!> \param vxc_rhob_g ...
!> \param vxc_taua_g ...
!> \param vxc_taub_g ...
!> \param exc_local ...
!> \param compute_virial ...
!> \param virial6_local ...
!> \param ng_coarse ...
!> \param gidx_ptr ...
!> \param nfuncs ...
!> \param func_ids ...
!> \param func_fams ...
!> \param func_scales ...
!> \param has_grad ...
!> \param rho_cutoff ...
!> \param drho_cutoff ...
!> \param tau_cutoff ...
!> \return ...
! **************************************************************************************************
   FUNCTION fft_gpu_xc_mgga_fused_uks_gspace_ps(fine_grid, rhoa_g, rhob_g, taua_g, taub_g, has_tau, &
                                                vxc_rhoa_g, vxc_rhob_g, vxc_taua_g, vxc_taub_g, &
                                                exc_local, compute_virial, virial6_local, &
                                                ng_coarse, gidx_ptr, &
                                                nfuncs, func_ids, func_fams, func_scales, &
                                                has_grad, rho_cutoff, drho_cutoff, tau_cutoff) RESULT(handled)
      TYPE(pw_grid_type), INTENT(IN), TARGET             :: fine_grid
      TYPE(pw_c1d_gs_type), INTENT(IN), TARGET           :: rhoa_g, rhob_g
      TYPE(pw_c1d_gs_type), INTENT(IN), OPTIONAL, TARGET :: taua_g, taub_g
      LOGICAL, INTENT(IN)                                :: has_tau
      TYPE(pw_c1d_gs_type), INTENT(INOUT), TARGET        :: vxc_rhoa_g, vxc_rhob_g
      TYPE(pw_c1d_gs_type), INTENT(INOUT), OPTIONAL, &
         TARGET                                          :: vxc_taua_g, vxc_taub_g
      REAL(KIND=dp), INTENT(OUT)                         :: exc_local
      LOGICAL, INTENT(IN)                                :: compute_virial
      REAL(KIND=dp), DIMENSION(6), INTENT(OUT)           :: virial6_local
      INTEGER, INTENT(IN)                                :: ng_coarse
      INTEGER, DIMENSION(:), POINTER                     :: gidx_ptr
      INTEGER, INTENT(IN)                                :: nfuncs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: func_ids, func_fams
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: func_scales
      LOGICAL, INTENT(IN)                                :: has_grad
      REAL(KIND=dp), INTENT(IN)                          :: rho_cutoff, drho_cutoff, tau_cutoff
      LOGICAL                                            :: handled

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fft_gpu_xc_mgga_fused_uks_gspace_ps'

      COMPLEX(KIND=dp), POINTER                          :: ptr_rhoag, ptr_rhobg, ptr_tauag, &
                                                            ptr_taubg, ptr_vrhoag, ptr_vrhobg, &
                                                            ptr_vtauag, ptr_vtaubg
      INTEGER                                            :: g_pos, handle, ip, ix, mg, mmax, mpr, &
                                                            ngpts_gs, nm, nmaps, nr, numtask, &
                                                            nx_loc
      INTEGER(KIND=C_INT), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: c_fams, c_ids
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: b_rcount, b_rdispl, b_scount, b_sdispl, &
                                                            f_rcount, f_rdispl, f_scount, &
                                                            f_sdispl, p2p
      INTEGER, DIMENSION(2)                              :: r_dim
      INTEGER, DIMENSION(:), POINTER                     :: n, nloc, nyzray
      INTEGER, DIMENSION(:, :, :, :), POINTER            :: bo
      INTEGER, POINTER                                   :: ptr_ghatmap, ptr_gidx, ptr_nray, ptr_yzp
      REAL(KIND=C_DOUBLE), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: c_scales
      REAL(KIND=dp)                                      :: scale_fwd
      REAL(KIND=dp), POINTER                             :: ptr_gvec
      TYPE(C_PTR)                                        :: c_ghatmap, c_gidx, c_gvec, c_nray, &
                                                            c_rhoag, c_rhobg, c_tauag, c_taubg, &
                                                            c_vrhoag, c_vrhobg, c_vtauag, &
                                                            c_vtaubg, c_yzp
      TYPE(mp_cart_type)                                 :: rs_group
      INTERFACE
         SUBROUTINE fft_gpu_xc_mgga_fused_uks_gspace_200_c( &
            rhoa_g, rhob_g, taua_g, taub_g, vxc_rhoa_g_out, vxc_rhob_g_out, &
            vxc_taua_g_out, vxc_taub_g_out, exc_local_out, compute_virial, virial6_out, &
            ng_coarse, gidx, nfuncs, func_ids, func_fams, func_scales, has_grad, has_tau, &
            rho_cutoff, drho_cutoff, tau_cutoff, scale_fwd, npts_loc, npts_glob, nm, mmax, &
            np, ngpts, nmaps, ghatmap, g_vec, yzp, nray, f_scount, f_sdispl, f_rcount, &
            f_rdispl, b_scount, b_sdispl, b_rcount, b_rdispl, fcomm) &
            BIND(C, name="fft_gpu_xc_mgga_fused_uks_gspace_200_c")
            IMPORT
            TYPE(C_PTR), INTENT(IN), VALUE               :: rhoa_g, rhob_g, taua_g, taub_g, &
                                                            gidx, ghatmap, g_vec, yzp, nray
            TYPE(C_PTR), VALUE                           :: vxc_rhoa_g_out, vxc_rhob_g_out, &
                                                            vxc_taua_g_out, vxc_taub_g_out
            REAL(KIND=C_DOUBLE), INTENT(OUT)             :: exc_local_out
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: compute_virial, ng_coarse
            REAL(KIND=C_DOUBLE), DIMENSION(6), INTENT(OUT) :: virial6_out
            INTEGER(KIND=C_INT), INTENT(IN), VALUE       :: nfuncs, has_grad, has_tau, nm, mmax, &
                                                            np, ngpts, nmaps, fcomm
            INTEGER(KIND=C_INT), DIMENSION(*), INTENT(IN):: func_ids, func_fams, npts_loc, &
                                                            npts_glob, f_scount, f_sdispl, &
                                                            f_rcount, f_rdispl, b_scount, &
                                                            b_sdispl, b_rcount, b_rdispl
            REAL(KIND=C_DOUBLE), DIMENSION(*), INTENT(IN):: func_scales
            REAL(KIND=C_DOUBLE), INTENT(IN), VALUE       :: rho_cutoff, drho_cutoff, tau_cutoff, &
                                                            scale_fwd
         END SUBROUTINE fft_gpu_xc_mgga_fused_uks_gspace_200_c
      END INTERFACE

      handled = .FALSE.
      exc_local = 0.0_dp
      virial6_local = 0.0_dp
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel) && defined(__LIBXC) && !defined(__NO_OFFLOAD_LIBXC)
      IF (.NOT. fine_grid%para%ray_distribution) RETURN
      rs_group = fine_grid%para%group
      r_dim = rs_group%num_pe_cart
      IF (r_dim(2) /= 1) RETURN

      CALL timeset(routineN, handle)
      n => fine_grid%npts
      nloc => fine_grid%npts_local
      nyzray => fine_grid%para%nyzray
      bo => fine_grid%para%bo
      g_pos = rs_group%mepos
      numtask = rs_group%num_pe
      mg = SIZE(fine_grid%grays, 2)
      mmax = MAX(mg, 1)

      ALLOCATE (p2p(0:numtask - 1))
      CALL rs_group%rank_compare(rs_group, p2p)
      ALLOCATE (f_scount(0:numtask - 1), f_sdispl(0:numtask - 1), f_rcount(0:numtask - 1), f_rdispl(0:numtask - 1))
      ALLOCATE (b_scount(0:numtask - 1), b_sdispl(0:numtask - 1), b_rcount(0:numtask - 1), b_rdispl(0:numtask - 1))
      mpr = p2p(g_pos)
      nm = MAXVAL(nyzray(0:numtask - 1))
      nr = nyzray(g_pos)
      nx_loc = bo(2, 1, mpr, 2) - bo(1, 1, mpr, 2) + 1
      DO ip = 0, numtask - 1
         ix = p2p(ip)
         f_scount(ip) = nyzray(ip)*nx_loc
         f_sdispl(ip) = nm*nx_loc*ip
         f_rcount(ip) = nr*(bo(2, 1, ix, 2) - bo(1, 1, ix, 2) + 1)
         f_rdispl(ip) = nr*(bo(1, 1, ix, 2) - 1)
         b_scount(ip) = f_rcount(ip)
         b_sdispl(ip) = f_rdispl(ip)
         b_rcount(ip) = f_scount(ip)
         b_rdispl(ip) = f_sdispl(ip)
      END DO

      ngpts_gs = SIZE(fine_grid%gsq)
      nmaps = SIZE(fine_grid%g_hatmap, 2)
      IF (SIZE(rhoa_g%array) > 0) THEN
         ptr_rhoag => rhoa_g%array(1); ptr_rhobg => rhob_g%array(1)
         ptr_vrhoag => vxc_rhoa_g%array(1); ptr_vrhobg => vxc_rhob_g%array(1)
         c_rhoag = c_loc(ptr_rhoag); c_rhobg = c_loc(ptr_rhobg)
         c_vrhoag = c_loc(ptr_vrhoag); c_vrhobg = c_loc(ptr_vrhobg)
         IF (has_tau) THEN
            ptr_tauag => taua_g%array(1); ptr_taubg => taub_g%array(1)
            ptr_vtauag => vxc_taua_g%array(1); ptr_vtaubg => vxc_taub_g%array(1)
            c_tauag = c_loc(ptr_tauag); c_taubg = c_loc(ptr_taubg)
            c_vtauag = c_loc(ptr_vtauag); c_vtaubg = c_loc(ptr_vtaubg)
         ELSE
            c_tauag = C_NULL_PTR; c_taubg = C_NULL_PTR
            c_vtauag = C_NULL_PTR; c_vtaubg = C_NULL_PTR
         END IF
      ELSE
         c_rhoag = C_NULL_PTR; c_rhobg = C_NULL_PTR
         c_vrhoag = C_NULL_PTR; c_vrhobg = C_NULL_PTR
         c_tauag = C_NULL_PTR; c_taubg = C_NULL_PTR
         c_vtauag = C_NULL_PTR; c_vtaubg = C_NULL_PTR
      END IF
      IF (ngpts_gs > 0) THEN
         ptr_gvec => fine_grid%g(1, 1); c_gvec = c_loc(ptr_gvec)
         ptr_ghatmap => fine_grid%g_hatmap(1, 1); c_ghatmap = c_loc(ptr_ghatmap)
      ELSE
         c_gvec = C_NULL_PTR; c_ghatmap = C_NULL_PTR
      END IF
      IF (ng_coarse > 0 .AND. ASSOCIATED(gidx_ptr)) THEN
         ptr_gidx => gidx_ptr(1); c_gidx = c_loc(ptr_gidx)
      ELSE
         c_gidx = C_NULL_PTR
      END IF

      ptr_yzp => fine_grid%para%yzp(1, 1, 0)
      ptr_nray => nyzray(0)
      c_yzp = c_loc(ptr_yzp); c_nray = c_loc(ptr_nray)

      ALLOCATE (c_ids(nfuncs), c_fams(nfuncs), c_scales(nfuncs))
      c_ids(:) = INT(func_ids(1:nfuncs), KIND=C_INT)
      c_fams(:) = INT(func_fams(1:nfuncs), KIND=C_INT)
      c_scales(:) = REAL(func_scales(1:nfuncs), KIND=C_DOUBLE)
      scale_fwd = 1.0_dp/(REAL(n(1), dp)*REAL(n(2), dp)*REAL(n(3), dp))

      CALL fft_gpu_xc_mgga_fused_uks_gspace_200_c( &
         c_rhoag, c_rhobg, c_tauag, c_taubg, c_vrhoag, c_vrhobg, c_vtauag, c_vtaubg, &
         exc_local, MERGE(1_C_INT, 0_C_INT, compute_virial), virial6_local, &
         INT(ng_coarse, C_INT), c_gidx, INT(nfuncs, C_INT), c_ids, c_fams, c_scales, &
         MERGE(1_C_INT, 0_C_INT, has_grad), MERGE(1_C_INT, 0_C_INT, has_tau), &
         REAL(rho_cutoff, C_DOUBLE), REAL(drho_cutoff, C_DOUBLE), REAL(tau_cutoff, C_DOUBLE), &
         REAL(scale_fwd, C_DOUBLE), nloc, n, INT(nm, C_INT), INT(mmax, C_INT), &
         INT(numtask, C_INT), INT(ngpts_gs, C_INT), INT(nmaps, C_INT), c_ghatmap, c_gvec, &
         c_yzp, c_nray, f_scount, f_sdispl, f_rcount, f_rdispl, &
         b_scount, b_sdispl, b_rcount, b_rdispl, rs_group%get_handle())

      DEALLOCATE (p2p, f_scount, f_sdispl, f_rcount, f_rdispl, &
                  b_scount, b_sdispl, b_rcount, b_rdispl, c_ids, c_fams, c_scales)
      handled = .TRUE.
      CALL timestop(handle)
#else
      MARK_USED(fine_grid); MARK_USED(rhoa_g); MARK_USED(rhob_g)
      MARK_USED(taua_g); MARK_USED(taub_g); MARK_USED(has_tau)
      MARK_USED(vxc_rhoa_g); MARK_USED(vxc_rhob_g)
      MARK_USED(vxc_taua_g); MARK_USED(vxc_taub_g)
      MARK_USED(compute_virial); MARK_USED(ng_coarse); MARK_USED(gidx_ptr)
      MARK_USED(nfuncs); MARK_USED(func_ids); MARK_USED(func_fams)
      MARK_USED(func_scales); MARK_USED(has_grad)
      MARK_USED(rho_cutoff); MARK_USED(drho_cutoff); MARK_USED(tau_cutoff)
#endif
   END FUNCTION fft_gpu_xc_mgga_fused_uks_gspace_ps

END MODULE fft_gpu
