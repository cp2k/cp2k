!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

#:include '../common/cp_linked_list.fypp'

MODULE cp_linked_list_xc_deriv
   USE xc_derivative_types,             ONLY: xc_derivative_p_type,&
                                              xc_derivative_type
#include "../base/base_uses.f90"

   #:mute
      #:set nametype1 = ['xc_deriv']
      #:set type1 = ['TYPE(xc_derivative_type), POINTER']
      #:set type1in = type1
      #:set type1out = type1

      #:set eq = ['=>']
      #:set arrayeq = eq
      #:set type1arrayEl = ['type(xc_derivative_p_type)']
      #:set arrayEl = ['%deriv']

      #:def get_private_routines()
! **************************************************************************************************
!> \brief private compare function
!> \param el1 ...
!> \param el2 ...
!> \return ...
! **************************************************************************************************
         FUNCTION cp_sll_deriv_less_q(el1, el2) RESULT(res)
            TYPE(xc_derivative_type), INTENT(IN)               :: el1, el2
            LOGICAL                                            :: res

            INTEGER                                            :: i

            res = SIZE(el1%split_desc) < SIZE(el2%split_desc)
            IF (SIZE(el1%split_desc) == SIZE(el2%split_desc)) THEN
               DO i = 1, SIZE(el1%split_desc)
                  IF (el1%split_desc(i) /= el2%split_desc(i)) THEN
                     res = el1%split_desc(i) < el2%split_desc(i)
                     EXIT
                  END IF
               END DO
            END IF
         END FUNCTION cp_sll_deriv_less_q
      #:enddef

      #:set private_routines = get_private_routines()
      #:set default_init = [' => NULL()']
   #:endmute

   $:inst(nametype1, type1, type1in, type1out, eq, arrayeq, type1arrayEl, arrayEl, private_routines, default_init)
END MODULE cp_linked_list_xc_deriv
