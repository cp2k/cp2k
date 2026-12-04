#!-------------------------------------------------------------------------------------------------!
#!   CP2K: A general program to perform molecular dynamics simulations                             !
#!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                  !
#!                                                                                                 !
#!   SPDX-License-Identifier: GPL-2.0-or-later                                                     !
#!-------------------------------------------------------------------------------------------------!

find_package(sirius 7.12 CONFIG REQUIRED)

# Older SIRIUS packages remain usable for ordinary PW_DFT calculations.
if(CP2K_USE_LIBTORCH)
  include(CheckFortranSourceCompiles)
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  get_target_property(CMAKE_REQUIRED_INCLUDES sirius::sirius
                      INTERFACE_INCLUDE_DIRECTORIES)
  block()
  set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  foreach(capability IN ITEMS POINT_XC XC_RESPONSE XC_SPINOR)
    if(capability STREQUAL "POINT_XC")
      set(symbols
          "sirius_set_xc_callback, sirius_set_xc_point_callback, &\n    sirius_set_xc_point_geometry_callbacks, sirius_update_xc_point_set"
      )
    elseif(capability STREQUAL "XC_RESPONSE")
      set(symbols
          "sirius_set_xc_point_hessian_callback, sirius_set_xc_response_tolerance, &\n    sirius_set_xc_quadrature_direction_callback"
      )
    else()
      set(symbols "sirius_set_xc_spinor_mode")
    endif()
    unset(CP2K_SIRIUS_${capability} CACHE)
    CHECK_Fortran_SOURCE_COMPILES(
      "program check_sirius\n  use sirius, only: ${symbols}\nend program"
      CP2K_SIRIUS_${capability} SRC_EXT F90)
  endforeach()
  endblock()
  cmake_pop_check_state()
endif()

add_library(cp2k::sirius INTERFACE IMPORTED)
target_link_libraries(cp2k::sirius INTERFACE sirius::sirius)
get_target_property(_sirius_type sirius::sirius TYPE)
if(_sirius_type STREQUAL "SHARED_LIBRARY")
  find_package(sirius_cxx CONFIG REQUIRED)
  target_link_libraries(cp2k::sirius
                        INTERFACE "$<LINK_ONLY:sirius::sirius_cxx>")
endif()
unset(_sirius_type)
set(Sirius_FOUND TRUE)
