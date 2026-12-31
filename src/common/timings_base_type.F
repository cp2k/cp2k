!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Types used by timings.F and timings_report.F
!>        The types in this module are used within dict or list, which are
!>          in turn used in timer_env_type from timings_type.F
!>        Due to the fortran restriction on circular module-dependencies these
!>        "inner-types" had to go into a separate module.
!> \par History
!>      12.2012 Created [ole]
!> \author Ole Schuett
! **************************************************************************************************
MODULE timings_base_type

   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              int_8

   IMPLICIT NONE
   PRIVATE

   TYPE routine_stat_type
      INTEGER       :: routine_id = -1
      CHARACTER(LEN=default_string_length) :: routineN = ""
      REAL(KIND=dp) :: excl_walltime_accu = 0.0_dp
      REAL(KIND=dp) :: incl_walltime_accu = 0.0_dp
      REAL(KIND=dp) :: excl_energy_accu = 0.0_dp
      REAL(KIND=dp) :: incl_energy_accu = 0.0_dp
      INTEGER       :: active_calls = 0
      INTEGER       :: total_calls = 0
      INTEGER       :: stackdepth_accu = 0
      LOGICAL       :: trace = .FALSE.
   END TYPE routine_stat_type

   TYPE call_stat_type
      INTEGER       :: total_calls = 0
      REAL(KIND=dp) :: incl_walltime_accu = 0.0_dp
      REAL(KIND=dp) :: incl_energy_accu = 0.0_dp
   END TYPE call_stat_type

   TYPE callstack_entry_type
      INTEGER       :: routine_id = -1
      REAL(KIND=dp) :: walltime_start = 0.0_dp
      REAL(KIND=dp) :: energy_start = 0.0_dp
   END TYPE callstack_entry_type

   TYPE routine_report_type
      CHARACTER(LEN=default_string_length) :: routineN = ""
      REAL(KIND=dp)                        :: max_icost = 0.0_dp
      REAL(KIND=dp)                        :: sum_icost = 0.0_dp
      REAL(KIND=dp)                        :: max_ecost = 0.0_dp
      REAL(KIND=dp)                        :: sum_ecost = 0.0_dp
      INTEGER                              :: max_irank = 0
      INTEGER                              :: max_erank = 0
      INTEGER(KIND=int_8)                  :: max_total_calls = 0
      INTEGER(KIND=int_8)                  :: sum_total_calls = 0
      INTEGER(KIND=int_8)                  :: sum_stackdepth = 0
   END TYPE routine_report_type

   PUBLIC :: routine_stat_type, call_stat_type, callstack_entry_type, routine_report_type

END MODULE timings_base_type

! **************************************************************************************************

