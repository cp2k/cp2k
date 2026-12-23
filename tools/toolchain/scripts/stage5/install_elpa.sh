#!/bin/bash -e

# TODO: Review and if possible fix shellcheck errors.
# shellcheck disable=all

[ "${BASH_SOURCE[0]}" ] && SCRIPT_NAME="${BASH_SOURCE[0]}" || SCRIPT_NAME=$0
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")/.." && pwd -P)"

# From https://elpa.mpcdf.mpg.de/software/tarball-archive/ELPA_TARBALL_ARCHIVE.html
elpa_ver="2026.02.002"
elpa_sha256="02e3c59fec53cd8eb66a4cc15fa4fbf190cf9654227223fb8ad55713e9427932"

source "${SCRIPT_DIR}"/common_vars.sh
source "${SCRIPT_DIR}"/tool_kit.sh
source "${SCRIPT_DIR}"/signal_trap.sh
source "${INSTALLDIR}"/toolchain.conf
source "${INSTALLDIR}"/toolchain.env

[ -f "${BUILDDIR}/setup_elpa" ] && rm "${BUILDDIR}/setup_elpa"

! [ -d "${BUILDDIR}" ] && mkdir -p "${BUILDDIR}"
cd "${BUILDDIR}"

case "${with_elpa}" in
  __INSTALL__)
    echo "==================== Installing ELPA ===================="
    pkg_install_dir="${INSTALLDIR}/elpa-${elpa_ver}"
    install_lock_file="${pkg_install_dir}/install_successful"
    enable_openmp="yes"

    # specific settings needed on CRAY Linux Environment
    if [ "$ENABLE_CRAY" = "__TRUE__" ]; then
      if [ ${CRAY_PRGENVCRAY} ]; then
        # extra LDFLAGS needed
        cray_ldflags="-dynamic"
      fi
      # enable_openmp="no"
    fi

    if verify_checksums "${install_lock_file}"; then
      echo "elpa-${elpa_ver} is already installed, skipping it."
    else
      require_env MATH_LIBS
      retrieve_package "${elpa_sha256}" "elpa-${elpa_ver}.tar.gz"
      echo "Installing from scratch into ${pkg_install_dir}"
      [ -d elpa-${elpa_ver} ] && rm -rf elpa-${elpa_ver}
      tar -xzf elpa-${elpa_ver}.tar.gz

      # elpa expect FC to be an mpi fortran compiler that is happy
      # with long lines, and that a bunch of libs can be found
      cd elpa-${elpa_ver}

      patch -l -p1 < "${SCRIPT_DIR}/stage5/elpa-${elpa_ver}-library-only.patch" \
        > elpa_library_only.patch.log 2>&1 || tail_excerpt elpa_library_only.patch.log

      # Backport the width-1 tail block fixes from ELPA branch bugfix_elpa2_65_65_64.
      patch -l -p1 < "${SCRIPT_DIR}/stage5/elpa-${elpa_ver}-nx1-tail-block.patch" \
        > elpa_nx1_tail_block.patch.log 2>&1 ||
        tail_excerpt elpa_nx1_tail_block.patch.log

      # Propagate a failed local Cholesky / invert_trm factorization collectively
      # instead of returning on one rank while the others block in MPI broadcasts.
      patch -l -p1 < "${SCRIPT_DIR}/stage5/elpa-${elpa_ver}-cholesky-error-propagation.patch" \
        > elpa_cholesky_error_propagation.patch.log 2>&1 ||
        tail_excerpt elpa_cholesky_error_propagation.patch.log

      # Ensure a successful installation of nVidia version built with "-std=c++14" flag
      # -i.bak: the in-place form BSD (macOS) and GNU sed both accept.
      sed -i.bak -e 's/creal(/__real__(/g' -e 's/cimag(/__imag__(/g' src/GPU/CUDA/cudaFunctions_template.h
      rm -f src/GPU/CUDA/cudaFunctions_template.h.bak

      # ELPA-2017xxxx enables AVX2 by default, switch off if machine doesn't support it.
      AVX_flag=""
      AVX512_flags=""
      FMA_flag=""
      SSE4_flag=""
      config_flags="--disable-avx-kernels --disable-avx2-kernels --disable-avx512-kernels --disable-sse-kernels --disable-sse-assembly-kernels"
      if [ "${TARGET_CPU}" = "native" ]; then
        if [ -f /proc/cpuinfo ] && [ "${SYSTEM_ARCH}" = "x86_64" ]; then
          has_AVX=$(grep '\bavx\b' /proc/cpuinfo 1> /dev/null && echo 'yes' || echo 'no')
          [ "${has_AVX}" = "yes" ] && AVX_flag="-mavx" || AVX_flag=""
          has_AVX2=$(grep '\bavx2\b' /proc/cpuinfo 1> /dev/null && echo 'yes' || echo 'no')
          [ "${has_AVX2}" = "yes" ] && AVX_flag="-mavx2"
          has_AVX512=$(grep '\bavx512f\b' /proc/cpuinfo 1> /dev/null && echo 'yes' || echo 'no')
          [ "${has_AVX512}" = "yes" ] && AVX512_flags="-mavx512f"
          FMA_flag=$(grep '\bfma\b' /proc/cpuinfo 1> /dev/null && echo '-mfma' || echo '-mno-fma')
          SSE4_flag=$(grep '\bsse4_1\b' /proc/cpuinfo 1> /dev/null && echo '-msse4' || echo '-mno-sse4')
          grep '\bavx512dq\b' /proc/cpuinfo 1> /dev/null && AVX512_flags+=" -mavx512dq"
          grep '\bavx512cd\b' /proc/cpuinfo 1> /dev/null && AVX512_flags+=" -mavx512cd"
          grep '\bavx512bw\b' /proc/cpuinfo 1> /dev/null && AVX512_flags+=" -mavx512bw"
          grep '\bavx512vl\b' /proc/cpuinfo 1> /dev/null && AVX512_flags+=" -mavx512vl"
          config_flags="--enable-avx-kernels=${has_AVX} --enable-avx2-kernels=${has_AVX2} --enable-avx512-kernels=${has_AVX512}"
        fi
      fi
      for TARGET in "cpu" "nvidia"; do
        [ "$TARGET" = "nvidia" ] && [ "$ENABLE_CUDA" != "__TRUE__" ] && continue
        echo "Installing from scratch into ${pkg_install_dir}/${TARGET}"

        gnu_ldflags="-Wl,--allow-multiple-definition -Wl,--enable-new-dtags"
        elpa_cpp="cpp -E"
        elpa_fortran_cpp="cpp -P -traditional -Wall -Werror"
        if [ "$(uname)" = "Darwin" ]; then
          gnu_ldflags=""
          # Apple's /usr/bin/cpp fails with "cc: error: no input files" on
          # ELPA's "cpp ... <file> -o <out>" calls, thus use the GNU preprocessor.
          elpa_cpp="${CC} -E"
          elpa_fortran_cpp="${CC} -E -x c -P -traditional -Wall -Werror"
          config_flags="${config_flags} --enable-affinity-checking=no"
        fi

        mkdir -p "build_${TARGET}"
        cd "build_${TARGET}"
        ../configure --prefix="${pkg_install_dir}/${TARGET}/" \
          --libdir="${pkg_install_dir}/${TARGET}/lib" \
          --enable-openmp=${enable_openmp} \
          --enable-shared=yes \
          --disable-static \
          --with-test-programs=no \
          --disable-c-tests \
          --disable-cpp-tests \
          ${config_flags} \
          --enable-nvidia-gpu-kernels=$([ "$TARGET" = "nvidia" ] && echo "yes" || echo "no") \
          --with-cuda-path=${CUDA_PATH:-${CUDA_HOME:-/CUDA_HOME-notset}} \
          --with-NVIDIA-GPU-compute-capability=$([ "$TARGET" = "nvidia" ] && echo "sm_$ARCH_NUM" || echo "sm_35") \
          --without-cusolver \
          CUDA_CFLAGS="-std=c++14 -allow-unsupported-compiler" \
          OMPI_MCA_plm_rsh_agent=/bin/false \
          FC=${MPIFC} \
          CC=${MPICC} \
          CXX=${MPICXX} \
          CPP="${elpa_cpp}" \
          FCFLAGS="${FCFLAGS} ${MATH_CFLAGS} ${SCALAPACK_CFLAGS} ${AVX_flag} ${FMA_flag} ${SSE4_flag} ${AVX512_flags} -fno-lto" \
          CFLAGS="${CFLAGS} ${MATH_CFLAGS} ${SCALAPACK_CFLAGS} ${AVX_flag} ${FMA_flag} ${SSE4_flag} ${AVX512_flags} -fno-lto" \
          CXXFLAGS="${CXXFLAGS} ${MATH_CFLAGS} ${SCALAPACK_CFLAGS} ${AVX_flag} ${FMA_flag} ${SSE4_flag} ${AVX512_flags} -fno-lto" \
          LDFLAGS="${gnu_ldflags} ${MATH_LDFLAGS} ${SCALAPACK_LDFLAGS} ${cray_ldflags} -lstdc++" \
          LIBS="${SCALAPACK_LIBS} ${MATH_LIBS}" \
          > configure.log 2>&1 || tail_excerpt configure.log
        make -j $(get_nprocs) FORTRAN_CPP="${elpa_fortran_cpp}" > make.log 2>&1 || tail_excerpt make.log
        make install FORTRAN_CPP="${elpa_fortran_cpp}" > install.log 2>&1 || tail_excerpt install.log
        cd ..
      done
      cd ..
      write_checksums "${install_lock_file}" "${SCRIPT_DIR}/stage5/$(basename ${SCRIPT_NAME})" \
        "${SCRIPT_DIR}/stage5/elpa-${elpa_ver}-library-only.patch" \
        "${SCRIPT_DIR}/stage5/elpa-${elpa_ver}-nx1-tail-block.patch" \
        "${SCRIPT_DIR}/stage5/elpa-${elpa_ver}-cholesky-error-propagation.patch"
    fi
    ;;
  __SYSTEM__)
    echo "==================== Finding ELPA from system paths ===================="
    check_lib -lelpa_openmp "ELPA"
    pkg_install_dir="$(dirname $(dirname $(find_in_paths "libelpa_openmp.*" $LIB_PATHS)))"
    ;;
  __DONTUSE__) ;;

  *)
    echo "==================== Linking ELPA to user paths ===================="
    pkg_install_dir="${with_elpa}"
    check_dir "${pkg_install_dir}/include"
    check_dir "${pkg_install_dir}/lib"
    ;;
esac
if [ "$with_elpa" != "__DONTUSE__" ]; then
  if [ "$with_elpa" != "__SYSTEM__" ]; then
    cat << EOF >> "${BUILDDIR}/setup_elpa"
prepend_path PATH "${pkg_install_dir}/cpu/bin"
prepend_path LD_LIBRARY_PATH "${pkg_install_dir}/cpu/lib"
prepend_path LD_RUN_PATH "${pkg_install_dir}/cpu/lib"
prepend_path LIBRARY_PATH "${pkg_install_dir}/cpu/lib"
prepend_path PKG_CONFIG_PATH "${pkg_install_dir}/cpu/lib/pkgconfig"
prepend_path CMAKE_PREFIX_PATH "${pkg_install_dir}/cpu"
EOF
    if [ -d ${pkg_install_dir}/nvidia ]; then
      cat << EOF >> "${BUILDDIR}/setup_elpa"
prepend_path PATH "${pkg_install_dir}/nvidia/bin"
prepend_path LD_LIBRARY_PATH "${pkg_install_dir}/nvidia/lib"
prepend_path LD_RUN_PATH "${pkg_install_dir}/nvidia/lib"
prepend_path LIBRARY_PATH "${pkg_install_dir}/nvidia/lib"
prepend_path PKG_CONFIG_PATH "${pkg_install_dir}/nvidia/lib/pkgconfig"
prepend_path CMAKE_PREFIX_PATH "${pkg_install_dir}/nvidia"
EOF
    fi
  fi
  cat << EOF >> "${BUILDDIR}/setup_elpa"
export ELPA_VER="${elpa_ver}"
export ELPA_ROOT="${pkg_install_dir}"
EOF
  filter_setup "${BUILDDIR}/setup_elpa" "${SETUPFILE}"
fi

load "${BUILDDIR}/setup_elpa"
write_toolchain_env "${INSTALLDIR}"

cd "${ROOTDIR}"
report_timing "elpa"
