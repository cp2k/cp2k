#!-------------------------------------------------------------------------------------------------!
#!   CP2K: A general program to perform molecular dynamics simulations                             !
#!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                  !
#!                                                                                                 !
#!   SPDX-License-Identifier: GPL-2.0-or-later                                                     !
#!-------------------------------------------------------------------------------------------------!

# Conservative over-approximation of every construct recognized by
# tools/build_utils/fypp: comments (#!), line directives (#: $: @:), inline
# directives (${ #{ @{), and unescape sequences ($\ #\ @\ }\). Deliberately
# avoids duplicating fypp's full grammar regex so unusual/multiline directives
# are never missed.
function(_cp2k_file_needs_fypp FILE OUTVAR)
  file(READ "${FILE}" _content)
  # Kept as direct foreach args so trailing `\` is never merged with a list
  # separator.
  set(_hit FALSE)
  foreach(
    _tok
    "#:"
    "#!"
    "$:"
    "@:"
    "\${"
    "#{"
    "@{"
    "\$\\"
    "#\\"
    "@\\"
    "}\\")
    string(FIND "${_content}" "${_tok}" _pos)
    if(NOT _pos EQUAL -1)
      set(_hit TRUE)
      break()
    endif()
  endforeach()
  set(${OUTVAR}
      "${_hit}"
      PARENT_SCOPE)
endfunction()

# Script mode (-P): build-time guard ensuring plain Fortran sources have not
# gained fypp constructs since the last CMake configure.
if(CMAKE_SCRIPT_MODE_FILE)
  file(STRINGS "${PLAIN_LIST}" _plain_files)
  set(_check_all FALSE)
  if(NOT EXISTS "${STAMP}" OR "${CMAKE_CURRENT_LIST_FILE}" IS_NEWER_THAN
                              "${STAMP}")
    set(_check_all TRUE)
  endif()
  set(_stale_files)
  foreach(_f IN LISTS _plain_files)
    if(EXISTS "${_f}" AND (_check_all OR "${_f}" IS_NEWER_THAN "${STAMP}"))
      _cp2k_file_needs_fypp("${_f}" _needs_fypp)
      if(_needs_fypp)
        list(APPEND _stale_files "${_f}")
      endif()
    endif()
  endforeach()
  if(_stale_files)
    string(JOIN "\n  " _stale_msg ${_stale_files})
    message(
      FATAL_ERROR
        "Plain Fortran source(s) now contain fypp constructs; re-run CMake configure to enable fypp preprocessing:\n  ${_stale_msg}"
    )
  endif()
  file(TOUCH "${STAMP}")
  return()
endif()

if(NOT TARGET fypp)
  add_custom_target(fypp) # common target for all fypp calls
endif()

if(NOT TARGET cp2k_check_plain_fypp)
  add_custom_target(cp2k_check_plain_fypp)
endif()

# Use a system-provided fypp if available, otherwise the bundled one
find_program(
  FYPP_EXECUTABLE fypp
  DOC "The FYPP preprocessor"
  PATHS ../tools/build_utils)
if(NOT FYPP_EXECUTABLE)
  message(FATAL_ERROR "Failed to find the FYPP preprocessor.")
else()
  message(STATUS "FYPP preprocessor found.")
endif()

# https://gitlab.kitware.com/cmake/cmake/issues/18188
if((CMAKE_Fortran_COMPILER_ID STREQUAL "GNU") AND (CMAKE_VERSION
                                                   VERSION_GREATER_EQUAL 3.16))
  set(fypp_flags --line-numbering --line-marker-format=gfortran5)
endif()

# Do not add scanned .F files to CMAKE_CONFIGURE_DEPENDS (that would reconfigure
# on every Fortran edit). Instead, attach a single lightweight build-time check
# per call that re-scans only modified plain .F files and aborts with a
# reconfigure hint if any gained fypp constructs.
function(ADD_FYPP_SOURCES OUTVAR)
  cmake_parse_arguments(ARG "ALWAYS_FYPP" "" "" ${ARGN})
  set(outfiles)
  set(plainfiles)

  foreach(f ${ARG_UNPARSED_ARGUMENTS})
    # first we might need to make the input file absolute
    get_filename_component(f "${f}" ABSOLUTE)
    get_filename_component(ext "${f}" EXT)
    # get the relative path of the file to the current source dir
    file(RELATIVE_PATH rf "${CMAKE_CURRENT_SOURCE_DIR}" "${f}")
    # set the output filename of fypped sources
    set(of "${CMAKE_CURRENT_BINARY_DIR}/${rf}")

    if(NOT ARG_ALWAYS_FYPP AND "${f}" MATCHES "\\.F$")
      _cp2k_file_needs_fypp("${f}" _needs_fypp)
      if(NOT _needs_fypp)
        list(APPEND outfiles "${f}")
        list(APPEND plainfiles "${f}")
        continue()
      endif()
    endif()

    # create the output directory if it doesn't exist
    get_filename_component(d "${of}" PATH)
    if(NOT IS_DIRECTORY "${d}")
      file(MAKE_DIRECTORY "${d}")
    endif()

    if("${f}" MATCHES "\\.F$")
      # append the output file to the list of outputs
      list(APPEND outfiles "${of}")
      # now add the custom command to generate the output file
      add_custom_command(
        OUTPUT "${of}"
        COMMAND ${Python_EXECUTABLE} ${FYPP_EXECUTABLE} ARGS ${fypp_flags}
                "${f}" "${of}"
        MAIN_DEPENDENCY "${f}"
        VERBATIM)
    elseif("${f}" MATCHES "\\.h$")
      # append the output file to the list of outputs
      list(APPEND outfiles "${of}")
      # now add the custom command to generate the output file
      add_custom_command(
        OUTPUT "${of}"
        COMMAND ${Python_EXECUTABLE} ${FYPP_EXECUTABLE} ARGS "-F" "${f}" "${of}"
        DEPENDS "${f}")
    else()
      configure_file("${f}" "${of}" COPYONLY)
    endif()
  endforeach()

  if(plainfiles)
    set(_plain_list "${CMAKE_CURRENT_BINARY_DIR}/${OUTVAR}_plain_fypp.list")
    set(_plain_stamp "${CMAKE_CURRENT_BINARY_DIR}/${OUTVAR}_plain_fypp.stamp")
    string(JOIN "\n" _plain_text ${plainfiles})
    file(
      GENERATE
      OUTPUT "${_plain_list}"
      CONTENT "${_plain_text}\n")
    add_custom_command(
      OUTPUT "${_plain_stamp}"
      COMMAND ${CMAKE_COMMAND} -DPLAIN_LIST=${_plain_list}
              -DSTAMP=${_plain_stamp} -P "${CMAKE_CURRENT_FUNCTION_LIST_FILE}"
      DEPENDS ${plainfiles} "${_plain_list}"
              "${CMAKE_CURRENT_FUNCTION_LIST_FILE}"
      COMMENT "Checking plain Fortran sources for fypp directives (${OUTVAR})"
      VERBATIM)
    add_custom_target(cp2k_check_plain_fypp_${OUTVAR} DEPENDS "${_plain_stamp}")
    add_dependencies(cp2k_check_plain_fypp cp2k_check_plain_fypp_${OUTVAR})
  endif()

  # build a custom target to fypp seperately (required for example by the doc
  # target) cmake 3.27.5 seems to have issues with these two next commands. I do
  # not use the fypp target anyway

  # add_custom_target("fypp_${OUTVAR}" DEPENDS ${outfiles})
  # add_dependencies(fypp "fypp_${OUTVAR}")

  # set the output list in the calling scope
  set(${OUTVAR}
      ${outfiles}
      PARENT_SCOPE)
endfunction()
