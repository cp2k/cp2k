#!/bin/bash -e

# TODO: Review and if possible fix shellcheck errors.
# shellcheck disable=all

[ "${BASH_SOURCE[0]}" ] && SCRIPT_NAME="${BASH_SOURCE[0]}" || SCRIPT_NAME=$0
SCRIPT_DIR="$(cd "$(dirname "${SCRIPT_NAME}")/.." && pwd -P)"

dbcsr_ver="2.11.1"
dbcsr_sha256="ad936ea6cb2276fbe97463d40b2424f4b0dddd1494f0c85c90657e867db50a65"
source "${SCRIPT_DIR}"/common_vars.sh
source "${SCRIPT_DIR}"/tool_kit.sh
source "${SCRIPT_DIR}"/signal_trap.sh
source "${INSTALLDIR}"/toolchain.conf
source "${INSTALLDIR}"/toolchain.env

[ -f "${BUILDDIR}/setup_dbcsr" ] && rm "${BUILDDIR}/setup_dbcsr"

! [ -d "${BUILDDIR}" ] && mkdir -p "${BUILDDIR}"
cd "${BUILDDIR}"

case "${with_dbcsr}" in
  __INSTALL__)
    echo "==================== Installing DBCSR ===================="
    pkg_install_dir="${INSTALLDIR}/dbcsr-${dbcsr_ver}"
    install_lock_file="${pkg_install_dir}/install_successful"
    if verify_checksums "${install_lock_file}"; then
      echo "dbcsr-${dbcsr_ver} is already installed, skipping it."
    else
      retrieve_package "${dbcsr_sha256}" "dbcsr-${dbcsr_ver}.tar.gz"
      echo "Installing from scratch into ${pkg_install_dir}"
      [ -d dbcsr-${dbcsr_ver} ] && rm -rf dbcsr-${dbcsr_ver}
      tar -xzf dbcsr-${dbcsr_ver}.tar.gz
      cd dbcsr-${dbcsr_ver}
      # DBCSR predates GB10 and B200. Build native device code while
      # reusing the closest available libsmm_acc parameters.
      if [ "${ENABLE_CUDA}" == "__TRUE__" ] &&
        { [ "${GPUVER}" == "GB10" ] || [ "${GPUVER}" == "B200" ]; }; then
        if ! grep -q "${GPUVER}" CMakeLists.txt; then
          sed -i "s/    H100)/    H100\\n    ${GPUVER})/" CMakeLists.txt
          sed -i "/  set(GPU_ARCH_NUMBER_H100 90)/a\\  set(GPU_ARCH_NUMBER_${GPUVER} ${ARCH_NUM})" CMakeLists.txt
          cp src/acc/libsmm_acc/parameters/parameters_H100.json \
            "src/acc/libsmm_acc/parameters/parameters_${GPUVER}.json"
        fi
      fi
      CMAKE_OPTIONS="-DBUILD_TESTING=NO -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_BUILD_TYPE=Release -DCMAKE_VERBOSE_MAKEFILE=ON"
      CMAKE_OPTIONS="${CMAKE_OPTIONS} -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DUSE_OPENMP=ON -DWITH_EXAMPLES=NO"
      if [ "${with_libxs}" != "__DONTUSE__" ]; then
        CMAKE_OPTIONS="${CMAKE_OPTIONS} -DUSE_LIBXS=ON"
        if [ "${with_libxsmm}" != "__DONTUSE__" ]; then
          CMAKE_OPTIONS="${CMAKE_OPTIONS} -DUSE_LIBXSMM=ON"
        fi
      fi
      if [ "${MPI_MODE}" == "no" ]; then
        CMAKE_OPTIONS="${CMAKE_OPTIONS} -DUSE_MPI=OFF"
      else
        CMAKE_OPTIONS="${CMAKE_OPTIONS} -DUSE_MPI=ON -DUSE_MPI_F08=ON"
      fi
      # Use the bundled standalone fypp: CMake runs fypp with the Python found by
      # FindPython, which may lack the module of a system fypp (e.g. Homebrew).
      CMAKE_OPTIONS="${CMAKE_OPTIONS} -DFYPP_EXECUTABLE=${PWD}/tools/build_utils/fypp/bin/fypp"
      cmake -Bbuild-cpu \
        -DCMAKE_INSTALL_PREFIX=${pkg_install_dir} \
        ${CMAKE_OPTIONS} \
        > cmake-cpu.log 2>&1 || tail_excerpt cmake-cpu.log
      cmake --build build-cpu -t install -j $(get_nprocs) \
        > build-cpu.log 2>&1 || tail_excerpt build-cpu.log
      if [ "${ENABLE_CUDA}" == "__TRUE__" ]; then
        echo "Installing from scratch into ${pkg_install_dir}-cuda"
        CMAKE_OPTIONS_CUDA="${CMAKE_OPTIONS} -DUSE_ACCEL=cuda -DWITH_GPU=${GPUVER:-P100}"
        cmake -Bbuild-cuda \
          -DCMAKE_INSTALL_PREFIX=${pkg_install_dir}-cuda \
          ${CMAKE_OPTIONS_CUDA} \
          > cmake-cuda.log 2>&1 || tail_excerpt cmake-cuda.log
        cmake --build build-cuda -t install -j $(get_nprocs) \
          > build-cuda.log 2>&1 || tail_excerpt build-cuda.log
      fi
      if [ "${ENABLE_HIP}" == "__TRUE__" ]; then
        echo "Installing from scratch into ${pkg_install_dir}-hip"
        CMAKE_OPTIONS_HIP="${CMAKE_OPTIONS} -DUSE_ACCEL=hip -DWITH_GPU=${GPUVER:-Mi250}"
        cmake -Bbuild-hip \
          -DCMAKE_INSTALL_PREFIX=${pkg_install_dir}-hip \
          ${CMAKE_OPTIONS_HIP} \
          > cmake-hip.log 2>&1 || tail_excerpt cmake-hip.log
        cmake --build build-hip -t install -j $(get_nprocs) \
          > build-hip.log 2>&1 || tail_excerpt build-hip.log
      fi
      write_checksums "${install_lock_file}" "${SCRIPT_DIR}/stage9/$(basename ${SCRIPT_NAME})"
    fi
    ;;
  __SYSTEM__)
    echo "==================== Finding DBCSR from system paths ===================="
    check_lib -ldbcsr "dbcsr"
    ;;
  __DONTUSE__)
    report_error "DBCSR is a required dependency of CP2K and cannot be disabled"
    ;;
  *)
    echo "==================== Linking DBCSR to user paths ===================="
    pkg_install_dir="${with_dbcsr}"
    DBCSR_LIBDIR="${pkg_install_dir}/lib"
    [ -d "${pkg_install_dir}/lib64" ] && DBCSR_LIBDIR="${pkg_install_dir}/lib64"
    check_dir "${DBCSR_LIBDIR}"
    check_dir "${pkg_install_dir}/include"
    ;;
esac

if [ "${with_dbcsr}" != "__DONTUSE__" ]; then
  cat << EOF > "${BUILDDIR}/setup_dbcsr"
export DBCSR_VER="${dbcsr_ver}"
EOF
  if [ "${with_dbcsr}" != "__SYSTEM__" ]; then
    pkg_install_dir1="${pkg_install_dir}"
    if [ "${with_dbcsr}" = "__INSTALL__" ]; then
      if [ "${ENABLE_CUDA}" = "__TRUE__" ]; then
        pkg_install_dir1="${pkg_install_dir}-cuda"
      elif [ "${ENABLE_HIP}" = "__TRUE__" ]; then
        pkg_install_dir1="${pkg_install_dir}-hip"
      fi
    fi
    cat << EOF >> "${BUILDDIR}/setup_dbcsr"
prepend_path LD_LIBRARY_PATH "${pkg_install_dir1}/lib"
prepend_path LD_RUN_PATH "${pkg_install_dir1}/lib"
prepend_path LIBRARY_PATH "${pkg_install_dir1}/lib"
prepend_path CMAKE_PREFIX_PATH "${pkg_install_dir1}"
EOF
  fi
else
  touch "${BUILDDIR}/setup_dbcsr"
fi

filter_setup "${BUILDDIR}/setup_dbcsr" "${SETUPFILE}"

load "${BUILDDIR}/setup_dbcsr"
write_toolchain_env "${INSTALLDIR}"

cd "${ROOTDIR}"
report_timing "DBCSR"
