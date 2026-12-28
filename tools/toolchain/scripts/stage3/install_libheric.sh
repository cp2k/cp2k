#!/bin/bash -e

# TODO: Review and if possible fix shellcheck errors.
# shellcheck disable=all

[ "${BASH_SOURCE[0]}" ] && SCRIPT_NAME="${BASH_SOURCE[0]}" || SCRIPT_NAME=$0
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")/.." && pwd -P)"
libheric_ver="0.2"
libheric_sha256="81e30e9933b557cc30d110dd4d008b7cba3cc37b00791ec6c946fc2826869f07"

source "${SCRIPT_DIR}"/common_vars.sh
source "${SCRIPT_DIR}"/tool_kit.sh
source "${SCRIPT_DIR}"/signal_trap.sh
source "${INSTALLDIR}"/toolchain.conf
source "${INSTALLDIR}"/toolchain.env

[ -f "${BUILDDIR}/setup_libheric" ] && rm "${BUILDDIR}/setup_libheric"

! [ -d "${BUILDDIR}" ] && mkdir -p "${BUILDDIR}"
cd "${BUILDDIR}"

case "$with_libheric" in
  __INSTALL__)
    echo "==================== Installing LIBHERIC ===================="
    pkg_install_dir="${INSTALLDIR}/libheric-${libheric_ver}"
    install_lock_file="${pkg_install_dir}/install_successful"
    if verify_checksums "${install_lock_file}"; then
      echo "libheric-${libheric_ver} is already installed, skipping it."
    else
      if [ -z "${LIBINT2_ROOT:-}" ]; then
        report_error $LINENO "libheric requires libint, but LIBINT2_ROOT is unset. Enable it with --with-libint"
        exit 1
      fi

      echo "==================== Installing libheric ===================="
      libheric_pkg="libheric-${libheric_ver}.tar.gz"
      if [ ! -f "${libheric_pkg}" ] || ! checksum "${libheric_sha256}" "${libheric_pkg}"; then
        rm -f "${libheric_pkg}"
        download_pkg_from_urlpath "${libheric_sha256}" "refs/tags/v${libheric_ver}" \
          https://codeload.github.com/pc2/libheric/tar.gz "${libheric_pkg}"
      fi
      [ -d "libheric-${libheric_ver}" ] && rm -rf "libheric-${libheric_ver}"
      tar -xzf "${libheric_pkg}"
      cd libheric-${libheric_ver}
      cmake -Bbuild \
        -DCMAKE_INSTALL_PREFIX="${pkg_install_dir}" \
        -DCMAKE_C_COMPILER="${CC}" \
        -DCMAKE_CXX_COMPILER="${CXX}" \
        -DCMAKE_Fortran_COMPILER="${FC}" \
        -DCMAKE_INSTALL_LIBDIR="lib" \
        -DCMAKE_BUILD_TYPE=Release \
        -Dlibint2_ROOT="${LIBINT2_ROOT}" \
        > cmake.log 2>&1 || tail_excerpt cmake.log
      cmake --build build -t install -j $(get_nprocs) > build.log 2>&1 || tail_excerpt build.log
      write_checksums "${install_lock_file}" "${SCRIPT_DIR}/stage3/$(basename ${SCRIPT_NAME})"
    fi
    ;;
  __SYSTEM__)
    echo "==================== Finding LIBHERIC from system paths ===================="
    check_lib -lheric "libheric"
    pkg_install_dir="$(dirname $(dirname $(find_in_paths "liblibheric.*" $LIB_PATHS)))"
    ;;
  __DONTUSE__) ;;

  *)
    echo "==================== Linking LIBHERIC to user paths ===================="
    pkg_install_dir="${with_libheric}"
    check_dir "${pkg_install_dir}/lib"
    check_dir "${pkg_install_dir}/include"
    ;;
esac
if [ "$with_libheric" != "__DONTUSE__" ]; then
  cat << EOF > "${BUILDDIR}/setup_libheric"
export LIBHERIC_ROOT="${pkg_install_dir}"
export LIBHERIC_VER="${libheric_ver}"
EOF
  if [ "$with_libheric" != "__SYSTEM__" ]; then
    cat << EOF >> "${BUILDDIR}/setup_libheric"
prepend_path LD_LIBRARY_PATH "${pkg_install_dir}/lib"
prepend_path LD_RUN_PATH "${pkg_install_dir}/lib"
prepend_path LIBRARY_PATH "${pkg_install_dir}/lib"
prepend_path CMAKE_PREFIX_PATH "${pkg_install_dir}"
EOF
  fi
  filter_setup "${BUILDDIR}/setup_libheric" "${SETUPFILE}"
fi

load "${BUILDDIR}/setup_libheric"
write_toolchain_env "${INSTALLDIR}"

cd "${ROOTDIR}"
report_timing "libheric"
