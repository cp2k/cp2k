#!-------------------------------------------------------------------------------------------------!
#!   CP2K: A general program to perform molecular dynamics simulations                             !
#!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                  !
#!                                                                                                 !
#!   SPDX-License-Identifier: GPL-2.0-or-later                                                     !
#!-------------------------------------------------------------------------------------------------!

# CP2K calls Prokyon through Fortran bindings of its C interface, only the
# library itself is needed. Set CP2K_PROKYON_ROOT, Prokyon_ROOT or the
# environment variable PROKYON_ROOT to its install prefix.

include(FindPackageHandleStandardArgs)
include(cp2k_utils)

cp2k_set_default_paths(PROKYON "Prokyon")

# prokyon_omp is the OpenMP variant of the library, prokyon the serial one
cp2k_find_libraries(PROKYON prokyon_omp)
if(NOT CP2K_PROKYON_FOUND)
  cp2k_find_libraries(PROKYON prokyon)
endif()

find_package_handle_standard_args(Prokyon DEFAULT_MSG
                                  CP2K_PROKYON_LINK_LIBRARIES)

if(Prokyon_FOUND AND NOT TARGET cp2k::prokyon)
  add_library(cp2k::prokyon INTERFACE IMPORTED)
  set_target_properties(
    cp2k::prokyon PROPERTIES INTERFACE_LINK_LIBRARIES
                             "${CP2K_PROKYON_LINK_LIBRARIES}")
endif()

mark_as_advanced(CP2K_PROKYON_ROOT CP2K_PROKYON_LINK_LIBRARIES
                 CP2K_PROKYON_LIBRARIES)
