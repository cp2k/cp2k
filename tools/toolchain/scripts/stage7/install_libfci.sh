#!/bin/bash -e

# TODO: Review and if possible fix shellcheck errors.
# shellcheck disable=all

[ "${BASH_SOURCE[0]}" ] && SCRIPT_NAME="${BASH_SOURCE[0]}" || SCRIPT_NAME=$0
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")/.." && pwd -P)"

libfci_ver="0.2.0"
libfci_sha256="7975bcaa55bae2de74ac99cff9d54c66fa2c5c27fdc30b9ff15542c91171cc11"
libfci_archive="libfci-${libfci_ver}.tar.gz"

source "${SCRIPT_DIR}"/common_vars.sh
source "${SCRIPT_DIR}"/tool_kit.sh
source "${SCRIPT_DIR}"/signal_trap.sh
source "${INSTALLDIR}"/toolchain.conf
source "${INSTALLDIR}"/toolchain.env

[ -f "${BUILDDIR}/setup_libfci" ] && rm "${BUILDDIR}/setup_libfci"

! [ -d "${BUILDDIR}" ] && mkdir -p "${BUILDDIR}"
cd "${BUILDDIR}"

case "$with_libfci" in
  __DONTUSE__) ;;

  __INSTALL__)
    echo "==================== Installing libfci ===================="
    pkg_install_dir="${INSTALLDIR}/libfci-${libfci_ver}"
    install_lock_file="${pkg_install_dir}/install_successful"
    if verify_checksums "${install_lock_file}"; then
      echo "libfci-${libfci_ver} is already installed, skipping it."
    else
      retrieve_package "${libfci_sha256}" "${libfci_archive}"
      echo "Installing from scratch into ${pkg_install_dir}"
      [ -d "libfci-${libfci_ver}" ] && rm -rf "libfci-${libfci_ver}"
      mkdir "libfci-${libfci_ver}"
      tar -xzf "${libfci_archive}" -C "libfci-${libfci_ver}" --strip-components=1

      mkdir "libfci-${libfci_ver}/build"
      cd "libfci-${libfci_ver}/build"
      cmake \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_CXX_COMPILER="${CXX}" \
        -DLIBFCI_USE_OPENMP=ON \
        -DLIBFCI_ENABLE_ENSEMBLE=ON \
        -DEIGEN3_INCLUDE_DIR="${EIGEN_ROOT}/include/eigen3" \
        -DBUILD_TESTING=OFF \
        -DCMAKE_INSTALL_PREFIX="${pkg_install_dir}" \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DCMAKE_VERBOSE_MAKEFILE=ON \
        .. > cmake.log 2>&1 || tail_excerpt cmake.log
      make install -j $(get_nprocs) > build.log 2>&1 || tail_excerpt build.log
      write_checksums "${install_lock_file}" "${SCRIPT_DIR}/stage7/$(basename "${SCRIPT_NAME}")"
      cd ../..
    fi
    ;;
  __SYSTEM__)
    echo "==================== Finding libfci from system paths ===================="
    check_lib -lfci "libfci"
    pkg_install_dir="$(dirname $(dirname $(find_in_paths "libfci.*" $LIB_PATHS)))"
    ;;
  *)
    echo "==================== Linking libfci to user paths ===================="
    pkg_install_dir="${with_libfci}"
    LIBFCI_LIBDIR="${pkg_install_dir}/lib"
    [ -d "${pkg_install_dir}/lib64" ] && LIBFCI_LIBDIR="${pkg_install_dir}/lib64"
    check_dir "${LIBFCI_LIBDIR}"
    check_dir "${pkg_install_dir}/include"
    ;;
esac
if [ "$with_libfci" != "__DONTUSE__" ]; then
  cat << EOF > "${BUILDDIR}/setup_libfci"
export LIBFCI_VER="${libfci_ver}"
export LIBFCI_ROOT="${pkg_install_dir}"
EOF
  if [ "$with_libfci" != "__SYSTEM__" ]; then
    cat << EOF >> "${BUILDDIR}/setup_libfci"
prepend_path LD_LIBRARY_PATH "${pkg_install_dir}/lib"
prepend_path LD_RUN_PATH "${pkg_install_dir}/lib"
prepend_path LIBRARY_PATH "${pkg_install_dir}/lib"
prepend_path PKG_CONFIG_PATH "${pkg_install_dir}/lib/pkgconfig"
prepend_path CMAKE_PREFIX_PATH "${pkg_install_dir}"
EOF
  fi
  filter_setup "${BUILDDIR}/setup_libfci" "${SETUPFILE}"
fi

load "${BUILDDIR}/setup_libfci"
write_toolchain_env "${INSTALLDIR}"

cd "${ROOTDIR}"
report_timing "libfci"
