#!/bin/bash -e

# TODO: Review and if possible fix shellcheck errors.
# shellcheck disable=all

[ "${BASH_SOURCE[0]}" ] && SCRIPT_NAME="${BASH_SOURCE[0]}" || SCRIPT_NAME=$0
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")/.." && pwd -P)"

prokyon_ver="0.1.0"
prokyon_sha256="4180d77c15921a79a8caf299f59a3bded06dba496a5ab7f9da319e90c6b82574"
prokyon_pkg="prokyon-${prokyon_ver}.tar.gz"
prokyon_urlpath="https://github.com/brehm-group/prokyon/archive/refs/tags"

# shellcheck source=/dev/null
source "${SCRIPT_DIR}"/common_vars.sh
source "${SCRIPT_DIR}"/tool_kit.sh
source "${SCRIPT_DIR}"/signal_trap.sh
source "${INSTALLDIR}"/toolchain.conf
source "${INSTALLDIR}"/toolchain.env

[ -f "${BUILDDIR}/setup_prokyon" ] && rm "${BUILDDIR}/setup_prokyon"

! [ -d "${BUILDDIR}" ] && mkdir -p "${BUILDDIR}"
cd "${BUILDDIR}"

case "$with_prokyon" in
  __INSTALL__)
    echo "==================== Installing Prokyon ===================="
    pkg_install_dir="${INSTALLDIR}/prokyon-${prokyon_ver}"
    install_lock_file="${pkg_install_dir}/install_successful"
    if verify_checksums "${install_lock_file}"; then
      echo "prokyon-${prokyon_ver} is already installed, skipping it."
    else
      if [ -f "${prokyon_pkg}" ] && checksum "${prokyon_sha256}" "${prokyon_pkg}"; then
        echo "${prokyon_pkg} is found and checksum is right"
      else
        download_pkg_from_urlpath "${prokyon_sha256}" "v${prokyon_ver}.tar.gz" \
          "${prokyon_urlpath}" "${prokyon_pkg}"
      fi
      echo "Installing from scratch into ${pkg_install_dir}"
      [ -d prokyon-${prokyon_ver} ] && rm -rf prokyon-${prokyon_ver}
      tar -xzf ${prokyon_pkg}
      cd prokyon-${prokyon_ver}

      # Prokyon uses -march=native by default, such a library may not run on other CPUs
      if [ "${TARGET_CPU}" = "native" ]; then
        prokyon_march_native="ON"
      else
        prokyon_march_native="OFF"
      fi

      # CMake always chooses the Intel threading layer of MKL, which must not be mixed with the GNU
      # one. Pass the libraries that CP2K uses, without ScaLAPACK and BLACS.
      prokyon_math_flags=()
      if [ "${MATH_MODE}" = "mkl" ]; then
        prokyon_blas=""
        for lib in $(echo "${MKL_LIBS}" | grep -oE -- '-lmkl_[a-z0-9_]+' | grep -vE 'scalapack|blacs'); do
          prokyon_blas+="${MKLROOT}/lib/intel64/lib${lib#-l}.so;"
        done
        prokyon_blas+="-lpthread;-lm;-ldl"
        prokyon_math_flags+=("-DCMAKE_DISABLE_FIND_PACKAGE_OpenBLAS=TRUE")
        prokyon_math_flags+=("-DBLAS_LIBRARIES=${prokyon_blas}" "-DLAPACK_LIBRARIES=${prokyon_blas}")
      fi

      # Export only the functions of the Prokyon interface. Otherwise, the Eigen functions in Prokyon are
      # mixed at run time with those of other libraries, which can use another memory alignment.
      prokyon_linker_flags=()
      if [ "$(uname -s)" = "Linux" ]; then
        echo "{ global: prokyon_*; local: *; };" > prokyon.map
        prokyon_linker_flags+=("-DCMAKE_SHARED_LINKER_FLAGS=${LDFLAGS} -Wl,--version-script=${PWD}/prokyon.map")
      fi

      mkdir -p build
      cd build
      cmake \
        -DCMAKE_INSTALL_PREFIX="${pkg_install_dir}" \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_STATIC_LIB=OFF \
        -DUSE_MARCH_NATIVE=${prokyon_march_native} \
        "${prokyon_math_flags[@]}" \
        "${prokyon_linker_flags[@]}" \
        .. > cmake.log 2>&1 || tail_excerpt cmake.log
      make install -j $(get_nprocs) > make.log 2>&1 || tail_excerpt make.log
      write_checksums "${install_lock_file}" "${SCRIPT_DIR}/stage6/$(basename ${SCRIPT_NAME})"
    fi
    ;;
  __SYSTEM__)
    echo "==================== Finding Prokyon from system paths ===================="
    check_lib -lprokyon_omp "Prokyon"
    ;;
  __DONTUSE__) ;;
  *)
    echo "==================== Linking Prokyon to user paths ===================="
    pkg_install_dir="${with_prokyon}"
    check_dir "${pkg_install_dir}/lib"
    ;;
esac

# OpenBLAS 0.3.34 can deadlock if it is called in an OpenMP parallel region after the number of threads
# was set, as Prokyon does (OpenBLAS issue #5947). The OpenBLAS built by the toolchain is patched. Any
# other one is tested, because a patched version still has the same version number.
if [ "$with_prokyon" != "__DONTUSE__" ] && [ "${MATH_MODE}" = "openblas" ] &&
  [ "${with_openblas}" != "__INSTALL__" ]; then
  echo "Testing OpenBLAS in OpenMP parallel regions"
  cd "${BUILDDIR}"
  cat << 'EOF' > check_openblas.c
#include <omp.h>
#include <signal.h>
#include <stdlib.h>
#include <unistd.h>
void openblas_set_num_threads(int);
void dgemm_(const char *, const char *, const int *, const int *, const int *,
            const double *, const double *, const int *, const double *,
            const int *, const double *, double *, const int *);
static void timeout(int sig) {
  (void)sig;
  _exit(3);
}
int main(void) {
  const int n = 256;
  const double one = 1.0, zero = 0.0;
  double *a = calloc(n * n, sizeof(double));
  double *c = calloc(2 * n * n, sizeof(double));
  signal(SIGALRM, timeout);
  alarm(3);
  omp_set_dynamic(0);
  omp_set_max_active_levels(1);
  openblas_set_num_threads(2);
#pragma omp parallel num_threads(2)
  dgemm_("N", "N", &n, &n, &n, &one, a, &n, a, &n, &zero,
         c + omp_get_thread_num() * n * n, &n);
  return 0;
}
EOF
  openblas_status=0
  if ${CC} -fopenmp check_openblas.c -o check_openblas ${OPENBLAS_LDFLAGS} ${OPENBLAS_LIBS} \
    > check_openblas.log 2>&1; then
    ./check_openblas >> check_openblas.log 2>&1 || openblas_status=$?
  else
    openblas_status=1
  fi
  if [ ${openblas_status} -eq 3 ]; then
    report_warning ${LINENO} "Your OpenBLAS deadlocks in OpenMP parallel regions (OpenBLAS issue #5947).
CP2K runs with Prokyon will hang if MAX_THREADS is larger than 1. Use --with-openblas=install to build
the patched version of the toolchain, or use another version of OpenBLAS than 0.3.34."
  elif [ ${openblas_status} -ne 0 ]; then
    report_warning ${LINENO} "Could not test OpenBLAS, see ${BUILDDIR}/check_openblas.log"
  fi
fi

if [ "$with_prokyon" != "__DONTUSE__" ]; then
  cat << EOF > "${BUILDDIR}/setup_prokyon"
export PROKYON_VER="${prokyon_ver}"
EOF
  if [ "$with_prokyon" != "__SYSTEM__" ]; then
    cat << EOF >> "${BUILDDIR}/setup_prokyon"
export PROKYON_ROOT="${pkg_install_dir}"
prepend_path LD_LIBRARY_PATH "${pkg_install_dir}/lib"
prepend_path LD_RUN_PATH "${pkg_install_dir}/lib"
prepend_path LIBRARY_PATH "${pkg_install_dir}/lib"
prepend_path CMAKE_PREFIX_PATH "${pkg_install_dir}"
EOF
  fi
  filter_setup "${BUILDDIR}/setup_prokyon" "${SETUPFILE}"
fi

load "${BUILDDIR}/setup_prokyon"
write_toolchain_env "${INSTALLDIR}"

cd "${ROOTDIR}"
report_timing "prokyon"
