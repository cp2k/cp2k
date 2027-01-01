# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

import spack_repo.builtin.packages.fftw.package as builtin_fftw
from spack_repo.builtin.packages.fftw.package import Fftw as BuiltinFftw

from spack.package import *


class Fftw(BuiltinFftw):
    # For targets without known SIMD features like the generic target x86_64, the builtin recipe
    # enables the experimental generic SIMD codelets of FFTW (--enable-generic-simd128/256), which
    # cause wrong results with the wavelet Poisson solver for free boundary conditions. Build FFTW
    # without SIMD codelets instead like the toolchain does for --target-cpu=generic (see #7396).
    def configure(self, spec, prefix):
        builtin_executable = builtin_fftw.Executable

        def executable_without_generic_simd(name):
            exe = builtin_executable(name)

            def run(*args, **kwargs):
                drop = ("--enable-generic-simd128", "--enable-generic-simd256")
                return exe(*[arg for arg in args if arg not in drop], **kwargs)

            return run

        # The builtin configure method calls Executable("../configure") for each precision
        builtin_fftw.Executable = executable_without_generic_simd
        try:
            super().configure(spec, prefix)
        finally:
            builtin_fftw.Executable = builtin_executable
