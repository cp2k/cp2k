!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Contains routines for contraction without dgemms.
!> \notes Contracts Cartesian Gaussian integral blocks into spherical basis functions using
!>        separable 1D Cartesian-to-spherical transforms along non-s axes (in D -> C -> B -> A
!>        order without intermediate transposes) followed by radial weight accumulation into the
!>        target primitive block. Explicit sparse 1D transforms cover l = 1..4 (p..g); higher
!>        angular momenta fall back to a general unit-stride loop. Skipping s axes relies on
!>        CP2K's angular-preparation convention (T^(s)_11 = 1, with the common Cartesian
!>        normalization absorbed into radial weights in four_center_integral_preparation.F).
!>        The legacy -D__MAX_CONTR macro is no longer needed for code generation and is ignored
!>        here for backward compatibility.
!> \par History
!>      07.2009 created [Manuel Guidon]
!>      12.2026 replaced 4-axis Cartesian-product specializations with separable 1D transforms
!> \author Manuel Guidon
! **************************************************************************************************

#:set sparse_pd = [ &
   (3, [(2,), (3,), (1,)]), &
   (6, [(2,), (5,), (1, 4, 6), (3,), (1, 4)]) &
   ]
#:set sparse_fg = [ &
   (10, [(2, 7), (5,), (2, 7, 9), (3, 8, 10), (1, 4, 6), (3, 8), (1, 4)]), &
   (15, [(2, 7), (5, 12), (2, 7, 9), (5, 12, 14), (1, 4, 6, 11, 13, 15), &
         (3, 8, 10), (1, 6, 11, 13), (3, 8), (1, 4, 11)]) &
   ]
#:set sparse_all = sparse_pd + sparse_fg
#:set axis_info = [ &
   ("ncoa", "nsoa", "angular_a", "1"), &
   ("ncob", "nsob", "angular_b", "nsgfa"), &
   ("ncoc", "nsoc", "angular_c", "nsgfa*nsgfb"), &
   ("ncod", "nsod", "angular_d", "nsgfa*nsgfb*nsgfc") &
   ]
#:set pairs_2p = [(axis_info[i][0], axis_info[i][2], axis_info[i][3], &
   axis_info[j][0], axis_info[j][2], axis_info[j][3]) &
   for i in range(4) for j in range(i + 1, 4)]
#:set p_perm = (2, 3, 1)
#:def emit_buf_call(fn_call, ang, max_buf)
   #:if max_buf == 0
      CALL ${fn_call}$work, ${ang}$, buffer1)
      buf = 1
   #:elif max_buf == 1
      IF (buf == 0) THEN
         CALL ${fn_call}$work, ${ang}$, buffer1)
         buf = 1
      ELSE
         CALL ${fn_call}$buffer1, ${ang}$, buffer2)
         buf = 2
      END IF
   #:else
      IF (buf == 0) THEN
         CALL ${fn_call}$work, ${ang}$, buffer1)
         buf = 1
      ELSE IF (buf == 1) THEN
         CALL ${fn_call}$buffer1, ${ang}$, buffer2)
         buf = 2
      ELSE
         CALL ${fn_call}$buffer2, ${ang}$, buffer1)
         buf = 1
      END IF
   #:endif
#:enddef
#:def emit_sparse_outer_loop(rows)
   DO j = 1, no
      #:for m_idx, ks in enumerate(rows, start=1)
         DO i = 1, ni
            dst(i, ${m_idx}$, j) = ${" + ".join([f"src(i, {k}, j)*tmat({k}, {m_idx})" for k in ks])}$
         END DO
      #:endfor
   END DO
#:enddef
#:def emit_sparse_outer_fixed(rows, n_fixed)
   DO j = 1, no
      #:for m_idx, ks in enumerate(rows, start=1)
         dst(1:${n_fixed}$, ${m_idx}$, j) = ${" + ".join([f"src(1:{n_fixed}, {k}, j)*tmat({k}, {m_idx})" for k in ks])}$
      #:endfor
   END DO
#:enddef
#:def emit_sparse_outer(table, ni_max)
   #:for nc_v, rows in table
      CASE (${nc_v}$)
      #:if nc_v <= ni_max
         IF (ni == 3) THEN
            $:emit_sparse_outer_fixed(rows, 3)
         ELSE IF (ni == 6) THEN
            $:emit_sparse_outer_fixed(rows, 6)
            #:if nc_v == 10
         ELSE IF (ni == 10) THEN
               $:emit_sparse_outer_fixed(rows, 10)
            #:endif
         ELSE
            $:emit_sparse_outer_loop(rows)
         END IF
      #:else
         $:emit_sparse_outer_loop(rows)
      #:endif
   #:endfor
#:enddef

MODULE hfx_contraction_methods

   USE kinds,                           ONLY: dp
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE
   PUBLIC :: contract

#if defined(__LIBINT)
   INTEGER, PARAMETER :: nc_sparse_max = 15, &
                         ns_sparse_max = 9
#endif

CONTAINS

! **************************************************************************************************
!> \brief Contract Cartesian integrals into spherical basis functions.
!> \param ncoa Number of Cartesian functions on center A
!> \param ncob Number of Cartesian functions on center B
!> \param ncoc Number of Cartesian functions on center C
!> \param ncod Number of Cartesian functions on center D
!> \param nsoa Number of spherical functions on center A
!> \param nsob Number of spherical functions on center B
!> \param nsoc Number of spherical functions on center C
!> \param nsod Number of spherical functions on center D
!> \param n_a Angular momentum on center A
!> \param n_b Angular momentum on center B
!> \param n_c Angular momentum on center C
!> \param n_d Angular momentum on center D
!> \param nl_a Number of contractions on center A
!> \param nl_b Number of contractions on center B
!> \param nl_c Number of contractions on center C
!> \param nl_d Number of contractions on center D
!> \param work Cartesian integrals
!> \param angular_a Cartesian-to-spherical transformation on center A
!> \param angular_b Cartesian-to-spherical transformation on center B
!> \param angular_c Cartesian-to-spherical transformation on center C
!> \param angular_d Cartesian-to-spherical transformation on center D
!> \param weight_a Radial weights for the current primitive on center A
!> \param weight_b Radial weights for the current primitive on center B
!> \param weight_c Radial weights for the current primitive on center C
!> \param weight_d Radial weights for the current primitive on center D
!> \param nsgfa Leading dimension along center A in the full shell set
!> \param nsgfb Leading dimension along center B in the full shell set
!> \param nsgfc Leading dimension along center C in the full shell set
!> \param primitives Spherical integrals starting at the first element of the target block
!> \param buffer1 Work buffer
!> \param buffer2 Work buffer
! **************************************************************************************************
   SUBROUTINE contract(ncoa, ncob, ncoc, ncod, nsoa, nsob, nsoc, nsod, &
                       n_a, n_b, n_c, n_d, nl_a, nl_b, nl_c, nl_d, work, &
                       angular_a, angular_b, angular_c, angular_d, weight_a, weight_b, weight_c, weight_d, &
                       nsgfa, nsgfb, nsgfc, primitives, &
                       buffer1, buffer2)

      INTEGER, INTENT(IN)                                :: ncoa, ncob, ncoc, ncod, &
                                                            nsoa, nsob, nsoc, nsod, &
                                                            n_a, n_b, n_c, n_d, &
                                                            nl_a, nl_b, nl_c, nl_d
      REAL(dp), DIMENSION(ncoa*ncob*ncoc*ncod), INTENT(IN) :: work
      REAL(dp), DIMENSION(ncoa, nsoa), INTENT(IN)        :: angular_a
      REAL(dp), DIMENSION(ncob, nsob), INTENT(IN)        :: angular_b
      REAL(dp), DIMENSION(ncoc, nsoc), INTENT(IN)        :: angular_c
      REAL(dp), DIMENSION(ncod, nsod), INTENT(IN)        :: angular_d

      INTEGER, INTENT(IN)                                :: nsgfa, nsgfb, nsgfc
      REAL(dp), INTENT(INOUT) :: primitives(nsgfa, nsgfb, nsgfc, *)
      REAL(dp), DIMENSION(ncoa*ncob*ncoc*ncod)           :: buffer1, buffer2
      REAL(dp), INTENT(IN)                               :: weight_a(nl_a), weight_b(nl_b), &
                                                            weight_c(nl_c), weight_d(nl_d)

#if !defined(__LIBINT)
      MARK_USED(ncoa)
      MARK_USED(ncob)
      MARK_USED(ncoc)
      MARK_USED(ncod)
      MARK_USED(nsoa)
      MARK_USED(nsob)
      MARK_USED(nsoc)
      MARK_USED(nsod)
      MARK_USED(n_a)
      MARK_USED(n_b)
      MARK_USED(n_c)
      MARK_USED(n_d)
      MARK_USED(nl_a)
      MARK_USED(nl_b)
      MARK_USED(nl_c)
      MARK_USED(nl_d)
      MARK_USED(angular_a)
      MARK_USED(angular_b)
      MARK_USED(angular_c)
      MARK_USED(angular_d)
      MARK_USED(weight_a)
      MARK_USED(weight_b)
      MARK_USED(weight_c)
      MARK_USED(weight_d)
      MARK_USED(work)
      MARK_USED(nsgfa)
      MARK_USED(nsgfb)
      MARK_USED(nsgfc)
      MARK_USED(primitives(1, 1, 1, 1))
      MARK_USED(buffer1)
      MARK_USED(buffer2)
      CPABORT("HFX requires a CP2K build with libint.")
#else
      INTEGER                                            :: buf, n_active, n_out

      MARK_USED(n_a)
      MARK_USED(n_b)
      MARK_USED(n_c)
      MARK_USED(n_d)

      IF (ncoa == 1 .AND. ncob == 1 .AND. ncoc == 1 .AND. ncod == 1) THEN
         IF (nl_a == 1 .AND. nl_b == 1 .AND. nl_c == 1 .AND. nl_d == 1) THEN
            primitives(1, 1, 1, 1) = primitives(1, 1, 1, 1) + &
                                     (((weight_d(1)*weight_c(1))*weight_b(1))*weight_a(1))*work(1)
         ELSE
            CALL contract_ssss(nl_a, nl_b, nl_c, nl_d, work(1), &
                               weight_a, weight_b, weight_c, weight_d, &
                               nsgfa, nsgfb, nsgfc, primitives)
         END IF
         RETURN
      END IF

      n_active = MERGE(1, 0, ncoa > 1) + MERGE(1, 0, ncob > 1) + &
                 MERGE(1, 0, ncoc > 1) + MERGE(1, 0, ncod > 1)

      IF (n_active == 1) THEN
         #:for nc_i, ns_i, ang_i, s_i in axis_info
            IF (${nc_i}$ > 1 .AND. ${nc_i}$ <= nc_sparse_max) THEN
               CALL contract_1axis(${s_i}$, nsoa, nsob, nsoc, nsod, ${nc_i}$, ${ns_i}$, &
                                   nl_a, nl_b, nl_c, nl_d, work, ${ang_i}$, &
                                   weight_a, weight_b, weight_c, weight_d, &
                                   nsgfa, nsgfb, nsgfc, primitives)
               RETURN
            END IF
         #:endfor
      END IF

      IF (MAX(ncoa, ncob, ncoc, ncod) == 3) THEN
         IF (n_active == 2) THEN
            #:for nc_u, ang_u, s_u, nc_v, ang_v, s_v in pairs_2p[:-1]
               IF (${nc_u}$ == 3 .AND. ${nc_v}$ == 3) THEN
                  CALL contract_2p(${s_u}$, ${s_v}$, ncoa, ncob, ncoc, ncod, &
                                   nl_a, nl_b, nl_c, nl_d, work, ${ang_u}$, ${ang_v}$, &
                                   weight_a, weight_b, weight_c, weight_d, &
                                   nsgfa, nsgfb, nsgfc, primitives)
                  RETURN
               END IF
            #:endfor
            CALL contract_2p(${pairs_2p[-1][2]}$, ${pairs_2p[-1][5]}$, ncoa, ncob, ncoc, ncod, &
                             nl_a, nl_b, nl_c, nl_d, work, ${pairs_2p[-1][1]}$, ${pairs_2p[-1][4]}$, &
                             weight_a, weight_b, weight_c, weight_d, &
                             nsgfa, nsgfb, nsgfc, primitives)
         ELSE
            CALL contract_sp(ncoa, ncob, ncoc, ncod, nl_a, nl_b, nl_c, nl_d, work, &
                             angular_a, angular_b, angular_c, angular_d, &
                             weight_a, weight_b, weight_c, weight_d, &
                             nsgfa, nsgfb, nsgfc, primitives)
         END IF
         RETURN
      END IF

      ! In-order (D -> C -> B -> A) separable 1D transforms without intermediate transposes.
      #:set stages = [ &
         ("ncod", "nsod", "angular_d", "ncoa*ncob*ncoc", "1", 0), &
         ("ncoc", "nsoc", "angular_c", "ncoa*ncob", "n_out", 1), &
         ("ncob", "nsob", "angular_b", "ncoa", "n_out", 2), &
         ("ncoa", "nsoa", "angular_a", "", "n_out", 2) &
         ]
      buf = 0
      #:for nc_q, ns_q, ang_q, ni_q, no_q, max_b in stages
         IF (${nc_q}$ > 1) THEN
            #:if ni_q == ""
               $:emit_buf_call(f"transform_first({nc_q}, {ns_q}, {no_q}, ", ang_q, max_b)
            #:else
               IF (${ni_q}$ == 1) THEN
                  $:emit_buf_call(f"transform_first({nc_q}, {ns_q}, {no_q}, ", ang_q, max_b)
               ELSE
                  $:emit_buf_call(f"transform_outer({ni_q}, {nc_q}, {ns_q}, {no_q}, ", ang_q, max_b)
               END IF
            #:endif
         END IF
         #:if nc_q == "ncod"
            n_out = nsod
         #:elif nc_q != "ncoa"
            n_out = ${ns_q}$*n_out
         #:endif
      #:endfor

      #:def emit_acc_dispatch(bname)
         SELECT CASE (nsoa)
         CASE (1)
            CALL accumulate_s(nsob, nsoc, nsod, nl_a, nl_b, nl_c, nl_d, &
                              weight_a, weight_b, weight_c, weight_d, &
                              nsgfa, nsgfb, nsgfc, ${bname}$, primitives)
         CASE (3)
            CALL accumulate_p(nsob, nsoc, nsod, nl_a, nl_b, nl_c, nl_d, &
                              weight_a, weight_b, weight_c, weight_d, &
                              nsgfa, nsgfb, nsgfc, ${bname}$, primitives)
         CASE (5)
            CALL accumulate_d(nsob, nsoc, nsod, nl_a, nl_b, nl_c, nl_d, &
                              weight_a, weight_b, weight_c, weight_d, &
                              nsgfa, nsgfb, nsgfc, ${bname}$, primitives)
         CASE DEFAULT
            CALL accumulate_hi(nsoa, nsob, nsoc, nsod, nl_a, nl_b, nl_c, nl_d, &
                               weight_a, weight_b, weight_c, weight_d, &
                               nsgfa, nsgfb, nsgfc, ${bname}$, primitives)
         END SELECT
      #:enddef
      IF (buf == 1) THEN
         $:emit_acc_dispatch("buffer1")
      ELSE
         $:emit_acc_dispatch("buffer2")
      END IF

   CONTAINS

! **************************************************************************************************
!> \brief Contracted (s, s, s, s) quartet accumulation.
!> \param na ...
!> \param nb ...
!> \param nc_l ...
!> \param nd_l ...
!> \param val ...
!> \param wa ...
!> \param wb ...
!> \param wc ...
!> \param wd ...
!> \param na_s ...
!> \param nb_s ...
!> \param nc_s ...
!> \param prim ...
! **************************************************************************************************
      PURE SUBROUTINE contract_ssss(na, nb, nc_l, nd_l, val, wa, wb, wc, wd, na_s, nb_s, nc_s, prim)
         INTEGER, INTENT(IN)                                :: na, nb, nc_l, nd_l
         REAL(dp), INTENT(IN)                               :: val, wa(na), wb(nb), wc(nc_l), wd(nd_l)
         INTEGER, INTENT(IN)                                :: na_s, nb_s, nc_s
         REAL(dp), INTENT(INOUT)                            :: prim(*)

         INTEGER                                            :: ja, jb, jc, jd, ob, oc, od, s1, s2, s3
         REAL(dp)                                           :: w2, w3

         s1 = na_s
         s2 = na_s*nb_s
         s3 = s2*nc_s
         DO jd = 1, nd_l
            od = 1 + (jd - 1)*s3
            DO jc = 1, nc_l
               oc = od + (jc - 1)*s2
               w2 = (wd(jd)*wc(jc))*val
               DO jb = 1, nb
                  ob = oc + (jb - 1)*s1
                  w3 = w2*wb(jb)
                  DO ja = 0, na - 1
                     prim(ob + ja) = prim(ob + ja) + w3*wa(ja + 1)
                  END DO
               END DO
            END DO
         END DO
      END SUBROUTINE contract_ssss

! **************************************************************************************************
!> \brief Outer/middle-axis 1D Cartesian-to-spherical transform for p and d shells (ni >= 2).
!> \param ni Leading inner extent (product of untransformed inner axes)
!> \param nc Cartesian basis size on the transformed axis
!> \param ns Spherical basis size on the transformed axis
!> \param no Trailing outer extent (product of already-transformed outer axes)
!> \param src Input tensor of shape (ni, nc, no)
!> \param tmat Cartesian-to-spherical transformation matrix (nc, ns)
!> \param dst Output tensor of shape (ni, ns, no)
! **************************************************************************************************
      PURE SUBROUTINE transform_outer(ni, nc, ns, no, src, tmat, dst)
         INTEGER, INTENT(IN)                                :: ni, nc, ns, no
         REAL(dp), INTENT(IN)                               :: src(ni, nc, no), tmat(nc, ns)
         REAL(dp), INTENT(OUT)                              :: dst(ni, ns, no)

         INTEGER                                            :: i, j

         SELECT CASE (nc)
            $:emit_sparse_outer(sparse_pd, 10)
         CASE DEFAULT
            CALL transform_outer_fg(ni, nc, ns, no, src, tmat, dst)
         END SELECT
      END SUBROUTINE transform_outer

! **************************************************************************************************
!> \brief Outer/middle-axis 1D Cartesian-to-spherical transform for f, g, and l >= 5 shells.
!> \param ni Leading inner extent (product of untransformed inner axes)
!> \param nc Cartesian basis size on the transformed axis
!> \param ns Spherical basis size on the transformed axis
!> \param no Trailing outer extent (product of already-transformed outer axes)
!> \param src Input tensor of shape (ni, nc, no)
!> \param tmat Cartesian-to-spherical transformation matrix (nc, ns)
!> \param dst Output tensor of shape (ni, ns, no)
! **************************************************************************************************
      PURE SUBROUTINE transform_outer_fg(ni, nc, ns, no, src, tmat, dst)
         INTEGER, INTENT(IN)                                :: ni, nc, ns, no
         REAL(dp), INTENT(IN)                               :: src(ni, nc, no), tmat(nc, ns)
         REAL(dp), INTENT(OUT)                              :: dst(ni, ns, no)

         INTEGER                                            :: i, j, k, m
         REAL(dp)                                           :: c1

         SELECT CASE (nc)
            $:emit_sparse_outer(sparse_fg, 10)
         CASE DEFAULT
            DO j = 1, no
               DO m = 1, ns
                  c1 = tmat(1, m)
                  DO i = 1, ni
                     dst(i, m, j) = src(i, 1, j)*c1
                  END DO
                  DO k = 2, nc
                     c1 = tmat(k, m)
                     IF (ABS(c1) <= 0.0_dp) CYCLE
                     DO i = 1, ni
                        dst(i, m, j) = dst(i, m, j) + src(i, k, j)*c1
                     END DO
                  END DO
               END DO
            END DO
         END SELECT
      END SUBROUTINE transform_outer_fg

! **************************************************************************************************
!> \brief Innermost-axis 1D Cartesian-to-spherical transform (ni == 1).
!> \param nc ...
!> \param ns ...
!> \param no ...
!> \param src ...
!> \param tmat ...
!> \param dst ...
! **************************************************************************************************
      PURE SUBROUTINE transform_first(nc, ns, no, src, tmat, dst)
         INTEGER, INTENT(IN)                                :: nc, ns, no
         REAL(dp), INTENT(IN)                               :: src(nc, no), tmat(nc, ns)
         REAL(dp), INTENT(OUT)                              :: dst(ns, no)

         INTEGER                                            :: j, k, m
         REAL(dp)                                           :: acc

         SELECT CASE (nc)
            #:for nc_v, rows in sparse_all
               CASE (${nc_v}$)
               DO j = 1, no
                  #:for m_idx, ks in enumerate(rows, start=1)
                     dst(${m_idx}$, j) = ${" + ".join([f"src({k}, j)*tmat({k}, {m_idx})" for k in ks])}$
                  #:endfor
               END DO
            #:endfor
         CASE DEFAULT
            DO j = 1, no
               DO m = 1, ns
                  acc = 0.0_dp
                  DO k = 1, nc
                     acc = acc + src(k, j)*tmat(k, m)
                  END DO
                  dst(m, j) = acc
               END DO
            END DO
         END SELECT
      END SUBROUTINE transform_first

! **************************************************************************************************
!> \brief Fused transform and accumulation for quartets with a single non-s axis (p..g).
!> \param s_m Linear stride in prim along the active spherical axis (1, na_s, na_s*nb_s, or na_s*nb_s*nc_s)
!> \param nsa ...
!> \param nsb ...
!> \param nsc ...
!> \param nsd ...
!> \param nc ...
!> \param ns ...
!> \param na ...
!> \param nb ...
!> \param nc_l ...
!> \param nd_l ...
!> \param src ...
!> \param tmat ...
!> \param wa ...
!> \param wb ...
!> \param wc ...
!> \param wd ...
!> \param na_s Leading dimension of primitives along axis A
!> \param nb_s Leading dimension of primitives along axis B
!> \param nc_s Leading dimension of primitives along axis C
!> \param prim ...
! **************************************************************************************************
      PURE SUBROUTINE contract_1axis(s_m, nsa, nsb, nsc, nsd, nc, ns, na, nb, nc_l, nd_l, &
                                     src, tmat, wa, wb, wc, wd, na_s, nb_s, nc_s, prim)
         INTEGER, INTENT(IN)                                :: s_m, nsa, nsb, nsc, nsd, nc, ns, &
                                                               na, nb, nc_l, nd_l
         REAL(dp), INTENT(IN)                               :: src(nc), tmat(nc, ns), wa(na), &
                                                               wb(nb), wc(nc_l), wd(nd_l)
         INTEGER, INTENT(IN)                                :: na_s, nb_s, nc_s
         REAL(dp), INTENT(INOUT)                            :: prim(*)

         INTEGER                                            :: base, ja, jb, jc, jd, m, ob, oc, od, &
                                                               s_a, s_b, s_c, s_d
         REAL(dp)                                           :: tmp(ns_sparse_max), w, w2, w3

         SELECT CASE (nc)
            #:for nc_v, rows in sparse_all
               CASE (${nc_v}$)
               #:for m_idx, ks in enumerate(rows, start=1)
                  tmp(${m_idx}$) = ${" + ".join([f"src({k})*tmat({k}, {m_idx})" for k in ks])}$
               #:endfor
            #:endfor
         END SELECT

         IF (na == 1 .AND. nb == 1 .AND. nc_l == 1 .AND. nd_l == 1) THEN
            w = ((wd(1)*wc(1))*wb(1))*wa(1)
            IF (s_m == 1) THEN
               prim(1:ns) = prim(1:ns) + w*tmp(1:ns)
            ELSE
               DO m = 0, ns - 1
                  prim(1 + m*s_m) = prim(1 + m*s_m) + w*tmp(m + 1)
               END DO
            END IF
            RETURN
         END IF

         s_a = nsa
         s_b = nsb*na_s
         s_c = nsc*na_s*nb_s
         s_d = nsd*na_s*nb_s*nc_s
         #:def emit_1axis_unit(k_fixed)
            DO jd = 1, nd_l
               od = 1 + (jd - 1)*s_d
               DO jc = 1, nc_l
                  oc = od + (jc - 1)*s_c
                  w2 = wd(jd)*wc(jc)
                  DO jb = 1, nb
                     ob = oc + (jb - 1)*s_b
                     w3 = w2*wb(jb)
                     DO ja = 1, na
                        #:if k_fixed > 0
                           base = ob + (ja - 1)*${k_fixed}$
                           w = w3*wa(ja)
                           #:for i in range(k_fixed)
                              prim(base + ${i}$) = prim(base + ${i}$) + w*tmp(${i + 1}$)
                           #:endfor
                        #:else
                           base = ob + (ja - 1)*s_a
                           w = w3*wa(ja)
                           prim(base:base + ns - 1) = prim(base:base + ns - 1) + w*tmp(1:ns)
                        #:endif
                     END DO
                  END DO
               END DO
            END DO
         #:enddef

         IF (s_m == 1) THEN
            SELECT CASE (ns)
            CASE (3)
               $:emit_1axis_unit(3)
            CASE (5)
               $:emit_1axis_unit(5)
            CASE DEFAULT
               $:emit_1axis_unit(0)
            END SELECT
         ELSE
            DO jd = 1, nd_l
               od = 1 + (jd - 1)*s_d
               DO jc = 1, nc_l
                  oc = od + (jc - 1)*s_c
                  w2 = wd(jd)*wc(jc)
                  DO jb = 1, nb
                     ob = oc + (jb - 1)*s_b
                     w3 = w2*wb(jb)
                     DO ja = 1, na
                        base = ob + (ja - 1)*s_a
                        w = w3*wa(ja)
                        DO m = 0, ns - 1
                           prim(base + m*s_m) = prim(base + m*s_m) + w*tmp(m + 1)
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END IF
      END SUBROUTINE contract_1axis

! **************************************************************************************************
!> \brief Fused contraction for two-p quartets (ppss, psps, pssp, spps, spsp, sspp).
!> \param su Linear stride in prim along the inner active p axis
!> \param sv Linear stride in prim along the outer active p axis
!> \param na_c ...
!> \param nb_c ...
!> \param nc_c ...
!> \param nd_c ...
!> \param na ...
!> \param nb ...
!> \param nc_l ...
!> \param nd_l ...
!> \param src ...
!> \param ang_u ...
!> \param ang_v ...
!> \param wa ...
!> \param wb ...
!> \param wc ...
!> \param wd ...
!> \param na_s Leading dimension of primitives along axis A
!> \param nb_s Leading dimension of primitives along axis B
!> \param nc_s Leading dimension of primitives along axis C
!> \param prim ...
! **************************************************************************************************
      PURE SUBROUTINE contract_2p(su, sv, na_c, nb_c, nc_c, nd_c, na, nb, nc_l, nd_l, &
                                  src, ang_u, ang_v, wa, wb, wc, wd, na_s, nb_s, nc_s, prim)
         INTEGER, INTENT(IN)                                :: su, sv, na_c, nb_c, nc_c, nd_c, &
                                                               na, nb, nc_l, nd_l
         REAL(dp), INTENT(IN)                               :: src(3, 3), ang_u(3, 3), ang_v(3, 3), &
                                                               wa(na), wb(nb), wc(nc_l), wd(nd_l)
         INTEGER, INTENT(IN)                                :: na_s, nb_s, nc_s
         REAL(dp), INTENT(INOUT)                            :: prim(*)

         INTEGER                                            :: ja, jb, jc, jd, ob, oc, od, p, p2, &
                                                               p3, s1, s2, s3, sa_l, sb_l, sc_l, &
                                                               sd_l, su2
         REAL(dp)                                           :: u1, u2, u3, v1, v11, v12, v13, v2, &
                                                               v21, v22, v23, v3, v31, v32, v33, &
                                                               w, w2, w3

         u1 = ang_u(2, 1)
         u2 = ang_u(3, 2)
         u3 = ang_u(1, 3)
         v1 = ang_v(2, 1)
         v2 = ang_v(3, 2)
         v3 = ang_v(1, 3)
         #:for j, kj in enumerate(p_perm, start=1)
            #:for i, ki in enumerate(p_perm, start=1)
               v${i}$${j}$ = (src(${ki}$, ${kj}$)*u${i}$)*v${j}$
            #:endfor
         #:endfor
         su2 = 2*su

         s1 = na_s
         s2 = na_s*nb_s
         s3 = s2*nc_s
         sa_l = na_c
         sb_l = nb_c*s1
         sc_l = nc_c*s2
         sd_l = nd_c*s3

         DO jd = 1, nd_l
            od = 1 + (jd - 1)*sd_l
            DO jc = 1, nc_l
               oc = od + (jc - 1)*sc_l
               w2 = wd(jd)*wc(jc)
               DO jb = 1, nb
                  ob = oc + (jb - 1)*sb_l
                  w3 = w2*wb(jb)
                  DO ja = 1, na
                     p = ob + (ja - 1)*sa_l
                     w = w3*wa(ja)
                     #:for j, ptr in [(1, "p"), (2, "p2"), (3, "p3")]
                        #:if j == 2
                           p2 = p + sv
                        #:elif j == 3
                           p3 = p2 + sv
                        #:endif
                        prim(${ptr}$) = prim(${ptr}$) + w*v1${j}$
                        prim(${ptr}$+su) = prim(${ptr}$+su) + w*v2${j}$
                        prim(${ptr}$+su2) = prim(${ptr}$+su2) + w*v3${j}$
                     #:endfor
                  END DO
               END DO
            END DO
         END DO
      END SUBROUTINE contract_2p

! **************************************************************************************************
!> \brief Fused contraction for 3-p and 4-p quartets.
!> \param na_c ...
!> \param nb_c ...
!> \param nc_c ...
!> \param nd_c ...
!> \param na ...
!> \param nb ...
!> \param nc_l ...
!> \param nd_l ...
!> \param src ...
!> \param ang_a ...
!> \param ang_b ...
!> \param ang_c ...
!> \param ang_d ...
!> \param wa ...
!> \param wb ...
!> \param wc ...
!> \param wd ...
!> \param na_s ...
!> \param nb_s ...
!> \param nc_s ...
!> \param prim ...
! **************************************************************************************************
      PURE SUBROUTINE contract_sp(na_c, nb_c, nc_c, nd_c, na, nb, nc_l, nd_l, src, &
                                  ang_a, ang_b, ang_c, ang_d, wa, wb, wc, wd, &
                                  na_s, nb_s, nc_s, prim)
         INTEGER, INTENT(IN)                                :: na_c, nb_c, nc_c, nd_c, na, nb, &
                                                               nc_l, nd_l
         REAL(dp), INTENT(IN) :: src(na_c, nb_c, nc_c, nd_c), ang_a(na_c, na_c), &
                                 ang_b(nb_c, nb_c), ang_c(nc_c, nc_c), ang_d(nd_c, nd_c), wa(na), wb(nb), wc(nc_l), &
                                 wd(nd_l)
         INTEGER, INTENT(IN)                                :: na_s, nb_s, nc_s
         REAL(dp), INTENT(INOUT)                            :: prim(*)

         INTEGER, PARAMETER                                 :: perm_p(3) = [2, 3, 1]

         INTEGER                                            :: idx, kb, kc, kd, ma, mb, mc, md, p, &
                                                               pa(3), pb(3), pc(3), pc_b, pd(3), &
                                                               pd_b, s1, s2, s3
         REAL(dp)                                           :: sph(81), ta(3), tb(3), tc(3), &
                                                               td(3), w, w2

         #:for ax in ["a", "b", "c", "d"]
            IF (n${ax}$_c == 3) THEN
               p${ax}$ = perm_p
               t${ax}$ = [ang_${ax}$ (2, 1), ang_${ax}$ (3, 2), ang_${ax}$ (1, 3)]
            ELSE
               p${ax}$ (1) = 1
               t${ax}$ (1) = 1.0_dp
            END IF
         #:endfor

         s1 = na_s
         s2 = na_s*nb_s
         s3 = s2*nc_s

         IF (na == 1 .AND. nb == 1 .AND. nc_l == 1 .AND. nd_l == 1) THEN
            w = ((wd(1)*wc(1))*wb(1))*wa(1)
            DO md = 1, nd_c
               kd = pd(md)
               pd_b = 1 + (md - 1)*s3
               DO mc = 1, nc_c
                  kc = pc(mc)
                  pc_b = pd_b + (mc - 1)*s2
                  DO mb = 1, nb_c
                     kb = pb(mb)
                     p = pc_b + (mb - 1)*s1
                     w2 = (tb(mb)*tc(mc))*td(md)
                     IF (na_c == 3) THEN
                        prim(p) = prim(p) + w*((src(2, kb, kc, kd)*ta(1))*w2)
                        prim(p + 1) = prim(p + 1) + w*((src(3, kb, kc, kd)*ta(2))*w2)
                        prim(p + 2) = prim(p + 2) + w*((src(1, kb, kc, kd)*ta(3))*w2)
                     ELSE
                        prim(p) = prim(p) + w*(src(1, kb, kc, kd)*w2)
                     END IF
                  END DO
               END DO
            END DO
            RETURN
         END IF

         idx = 0
         DO md = 1, nd_c
            kd = pd(md)
            DO mc = 1, nc_c
               kc = pc(mc)
               DO mb = 1, nb_c
                  kb = pb(mb)
                  w2 = (tb(mb)*tc(mc))*td(md)
                  DO ma = 1, na_c
                     idx = idx + 1
                     sph(idx) = (src(pa(ma), kb, kc, kd)*ta(ma))*w2
                  END DO
               END DO
            END DO
         END DO

         IF (na_c == 3) THEN
            CALL accumulate_p(nb_c, nc_c, nd_c, na, nb, nc_l, nd_l, &
                              wa, wb, wc, wd, na_s, nb_s, nc_s, sph, prim)
         ELSE
            CALL accumulate_s(nb_c, nc_c, nd_c, na, nb, nc_l, nd_l, &
                              wa, wb, wc, wd, na_s, nb_s, nc_s, sph, prim)
         END IF
      END SUBROUTINE contract_sp

      #:def emit_fixed_accum_body(k, na_max)
         INTEGER, INTENT(IN)                                :: nsb, nsc, nsd, na, nb, nc_l, nd_l
         REAL(dp), INTENT(IN)                               :: wa(na), wb(nb), wc(nc_l), wd(nd_l)
         INTEGER, INTENT(IN)                                :: na_s, nb_s, nc_s
         REAL(dp), INTENT(IN)                               :: src(${k}$, nsb, nsc, nsd)
         REAL(dp), INTENT(INOUT)                            :: prim(*)

         INTEGER                                            :: ja, jb, jc, jd, mb, mc, md, ob, &
                                                               oc, od, p, pc_b, pd_b, s1, s2, s3, &
                                                               sb_l, sc_l, sd_l
         REAL(dp)                                           :: w, w1, w2, w3, &
                                                               ${", ".join([f"wa{j}" for j in range(1, na_max + 1)])}$

         s1 = na_s
         s2 = na_s*nb_s
         s3 = s2*nc_s
         sb_l = nsb*s1
         sc_l = nsc*s2
         sd_l = nsd*s3

         #:def emit_mb(nsb_fixed, base_expr)
            #:if nsb_fixed > 0
               #:for mb_i in range(1, nsb_fixed + 1)
                  #:set pe = base_expr if mb_i == 1 else f"{base_expr} + {mb_i - 1}*s1"
                  #:for i in range(k)
                     prim(${pe}$ + ${i}$) = prim(${pe}$ + ${i}$) + w*src(${i + 1}$, ${mb_i}$, mc, md)
                  #:endfor
               #:endfor
            #:else
               p = ${base_expr}$
               DO mb = 1, nsb
                  prim(p:p + ${k - 1}$) = prim(p:p + ${k - 1}$) + w*src(1:${k}$, mb, mc, md)
                  p = p + s1
               END DO
            #:endif
         #:enddef

         #:def emit_nest(nsb_fixed, na_fixed)
            DO jd = 1, nd_l
               od = 1 + (jd - 1)*sd_l
               w1 = wd(jd)
               DO md = 1, nsd
                  pd_b = od + (md - 1)*s3
                  DO jc = 1, nc_l
                     oc = pd_b + (jc - 1)*sc_l
                     w2 = w1*wc(jc)
                     DO mc = 1, nsc
                        pc_b = oc + (mc - 1)*s2
                        DO jb = 1, nb
                           ob = pc_b + (jb - 1)*sb_l
                           w3 = w2*wb(jb)
                           #:if na_fixed > 0
                              IF (ABS(w3) <= 0.0_dp) CYCLE
                              #:for ja_i in range(1, na_fixed + 1)
                                 w = w3*wa${ja_i}$
                                 $:emit_mb(nsb_fixed, "ob" if ja_i == 1 else f"ob + {(ja_i - 1)*k}")
                              #:endfor
                           #:else
                              DO ja = 1, na
                                 w = w3*wa(ja)
                                 IF (ABS(w) <= 0.0_dp) CYCLE
                                 $:emit_mb(nsb_fixed, f"ob + (ja - 1)*{k}")
                              END DO
                           #:endif
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         #:enddef

         SELECT CASE (nsb)
            #:for nsb_v in [1, 3, 5]
               CASE (${nsb_v}$)
               SELECT CASE (na)
                  #:for na_v in range(1, na_max + 1)
                     CASE (${na_v}$)
                     #:for j in range(1, na_v + 1)
                        wa${j}$ = wa(${j}$)
                     #:endfor
                     $:emit_nest(nsb_v, na_v)
                  #:endfor
               CASE DEFAULT
                  $:emit_nest(nsb_v, 0)
               END SELECT
            #:endfor
         CASE DEFAULT
            $:emit_nest(0, 0)
         END SELECT
      #:enddef

! **************************************************************************************************
!> \brief Accumulate a transformed spherical block with nsa == 3 in L1-tiled column-major order.
!> \param nsb ...
!> \param nsc ...
!> \param nsd ...
!> \param na ...
!> \param nb ...
!> \param nc_l ...
!> \param nd_l ...
!> \param wa ...
!> \param wb ...
!> \param wc ...
!> \param wd ...
!> \param na_s Leading dimension of primitives along axis A
!> \param nb_s Leading dimension of primitives along axis B
!> \param nc_s Leading dimension of primitives along axis C
!> \param src ...
!> \param prim ...
! **************************************************************************************************
      PURE SUBROUTINE accumulate_p(nsb, nsc, nsd, na, nb, nc_l, nd_l, &
                                   wa, wb, wc, wd, na_s, nb_s, nc_s, src, prim)
         $:emit_fixed_accum_body(3, 3)
      END SUBROUTINE accumulate_p

! **************************************************************************************************
!> \brief Accumulate a transformed spherical block with nsa == 5 in L1-tiled column-major order.
!> \param nsb ...
!> \param nsc ...
!> \param nsd ...
!> \param na ...
!> \param nb ...
!> \param nc_l ...
!> \param nd_l ...
!> \param wa ...
!> \param wb ...
!> \param wc ...
!> \param wd ...
!> \param na_s Leading dimension of primitives along axis A
!> \param nb_s Leading dimension of primitives along axis B
!> \param nc_s Leading dimension of primitives along axis C
!> \param src ...
!> \param prim ...
! **************************************************************************************************
      PURE SUBROUTINE accumulate_d(nsb, nsc, nsd, na, nb, nc_l, nd_l, &
                                   wa, wb, wc, wd, na_s, nb_s, nc_s, src, prim)
         $:emit_fixed_accum_body(5, 1)
      END SUBROUTINE accumulate_d

! **************************************************************************************************
!> \brief Accumulate a transformed spherical block with nsa >= 7 in L1-tiled column-major order.
!> \param nsa ...
!> \param nsb ...
!> \param nsc ...
!> \param nsd ...
!> \param na ...
!> \param nb ...
!> \param nc_l ...
!> \param nd_l ...
!> \param wa ...
!> \param wb ...
!> \param wc ...
!> \param wd ...
!> \param na_s Leading dimension of primitives along axis A
!> \param nb_s Leading dimension of primitives along axis B
!> \param nc_s Leading dimension of primitives along axis C
!> \param src ...
!> \param prim ...
! **************************************************************************************************
      PURE SUBROUTINE accumulate_hi(nsa, nsb, nsc, nsd, na, nb, nc_l, nd_l, &
                                    wa, wb, wc, wd, na_s, nb_s, nc_s, src, prim)
         INTEGER, INTENT(IN)                                :: nsa, nsb, nsc, nsd, na, nb, nc_l, &
                                                               nd_l
         REAL(dp), INTENT(IN)                               :: wa(na), wb(nb), wc(nc_l), wd(nd_l)
         INTEGER, INTENT(IN)                                :: na_s, nb_s, nc_s
         REAL(dp), INTENT(IN)                               :: src(nsa, nsb, nsc, nsd)
         REAL(dp), INTENT(INOUT)                            :: prim(*)

         INTEGER                                            :: ja, jb, jc, jd, ma, mb, mc, md, ob, &
                                                               oc, od, p, pc_b, pd_b, s1, s2, s3, &
                                                               sa_l, sb_l, sc_l, sd_l
         REAL(dp)                                           :: w, w1, w2, w3

         s1 = na_s
         s2 = na_s*nb_s
         s3 = s2*nc_s
         sa_l = nsa
         sb_l = nsb*s1
         sc_l = nsc*s2
         sd_l = nsd*s3

         #:def emit_hi(k)
            DO jd = 1, nd_l
               od = 1 + (jd - 1)*sd_l
               w1 = wd(jd)
               DO md = 1, nsd
                  pd_b = od + (md - 1)*s3
                  DO jc = 1, nc_l
                     oc = pd_b + (jc - 1)*sc_l
                     w2 = w1*wc(jc)
                     DO mc = 1, nsc
                        pc_b = oc + (mc - 1)*s2
                        DO jb = 1, nb
                           ob = pc_b + (jb - 1)*sb_l
                           w3 = w2*wb(jb)
                           DO ja = 1, na
                              w = w3*wa(ja)
                              p = ob + (ja - 1)*sa_l
                              DO mb = 1, nsb
                                 #:if k > 0
                                    prim(p:p + ${k - 1}$) = prim(p:p + ${k - 1}$) + w*src(1:${k}$, mb, mc, md)
                                 #:else
                                    DO ma = 1, nsa
                                       prim(p + ma - 1) = prim(p + ma - 1) + w*src(ma, mb, mc, md)
                                    END DO
                                 #:endif
                                 p = p + s1
                              END DO
                           END DO
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         #:enddef

         SELECT CASE (nsa)
         CASE (7)
            $:emit_hi(7)
         CASE (9)
            $:emit_hi(9)
         CASE DEFAULT
            $:emit_hi(0)
         END SELECT
      END SUBROUTINE accumulate_hi

! **************************************************************************************************
!> \brief Accumulate a transformed spherical block with nsa == 1 in monotonic column-major order.
!> \param nsb ...
!> \param nsc ...
!> \param nsd ...
!> \param na ...
!> \param nb ...
!> \param nc_l ...
!> \param nd_l ...
!> \param wa ...
!> \param wb ...
!> \param wc ...
!> \param wd ...
!> \param na_s Leading dimension of primitives along axis A
!> \param nb_s Leading dimension of primitives along axis B
!> \param nc_s Leading dimension of primitives along axis C
!> \param src ...
!> \param prim ...
! **************************************************************************************************
      PURE SUBROUTINE accumulate_s(nsb, nsc, nsd, na, nb, nc_l, nd_l, &
                                   wa, wb, wc, wd, na_s, nb_s, nc_s, src, prim)
         INTEGER, INTENT(IN)                                :: nsb, nsc, nsd, na, nb, nc_l, nd_l
         REAL(dp), INTENT(IN)                               :: wa(na), wb(nb), wc(nc_l), wd(nd_l)
         INTEGER, INTENT(IN)                                :: na_s, nb_s, nc_s
         REAL(dp), INTENT(IN)                               :: src(nsb, nsc, nsd)
         REAL(dp), INTENT(INOUT)                            :: prim(*)

         INTEGER                                            :: ja, jb, jc, jd, mb, mc, md, oc, od, &
                                                               p, pc_b, pd_b, s1, s2, s3, sb_l, &
                                                               sc_l, sd_l
         REAL(dp)                                           :: v, w1, w2, w3, wa1, wa2, wa3, wa4

         s1 = na_s
         s2 = na_s*nb_s
         s3 = s2*nc_s
         sb_l = nsb*s1
         sc_l = nsc*s2
         sd_l = nsd*s3

         #:def emit_s_inner(na_mode, mb_expr, p_expr)
            #:if na_mode == 1
               prim(${p_expr}$) = prim(${p_expr}$) + w3*src(${mb_expr}$, mc, md)
            #:elif na_mode > 1
               v = w3*src(${mb_expr}$, mc, md)
               #:for j in range(1, na_mode + 1)
                  prim(${p_expr}$ + ${j - 1}$) = prim(${p_expr}$ + ${j - 1}$) + v*wa${j}$
               #:endfor
            #:else
               v = w3*src(${mb_expr}$, mc, md)
               DO ja = 0, na - 1
                  prim(${p_expr}$ + ja) = prim(${p_expr}$ + ja) + v*wa(ja + 1)
               END DO
            #:endif
         #:enddef

         #:def emit_acc_s(na_mode, nsb_fixed)
            DO jd = 1, nd_l
               od = 1 + (jd - 1)*sd_l
               #:if na_mode == 1
                  w1 = wd(jd)*wa1
               #:else
                  w1 = wd(jd)
               #:endif
               DO md = 1, nsd
                  pd_b = od + (md - 1)*s3
                  DO jc = 1, nc_l
                     oc = pd_b + (jc - 1)*sc_l
                     w2 = w1*wc(jc)
                     DO mc = 1, nsc
                        pc_b = oc + (mc - 1)*s2
                        DO jb = 1, nb
                           p = pc_b + (jb - 1)*sb_l
                           w3 = w2*wb(jb)
                           #:if nsb_fixed > 0
                              #:for mb_i in range(1, nsb_fixed + 1)
                                 $:emit_s_inner(na_mode, str(mb_i), "p" if mb_i == 1 else f"p + {mb_i - 1}*s1")
                              #:endfor
                           #:else
                              DO mb = 1, nsb
                                 $:emit_s_inner(na_mode, "mb", "p")
                                 p = p + s1
                              END DO
                           #:endif
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         #:enddef

         SELECT CASE (na)
            #:for na_v in [1, 2, 3, 4]
               CASE (${na_v}$)
               #:for j in range(1, na_v + 1)
                  wa${j}$ = wa(${j}$)
               #:endfor
               SELECT CASE (nsb)
                  #:for nsb_v in [1, 3, 5]
                     CASE (${nsb_v}$)
                     $:emit_acc_s(na_v, nsb_v)
                  #:endfor
               CASE DEFAULT
                  $:emit_acc_s(na_v, 0)
               END SELECT
            #:endfor
         CASE DEFAULT
            $:emit_acc_s(0, 0)
         END SELECT
      END SUBROUTINE accumulate_s
#endif

   END SUBROUTINE contract

END MODULE hfx_contraction_methods
