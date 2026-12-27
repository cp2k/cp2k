# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.py_torch.package import PyTorch as BuiltinPyTorch

from spack.package import *


class PyTorch(BuiltinPyTorch):
    # Backport of https://github.com/spack/spack-packages/pull/8428 (remove when available)
    version("2.16.0", tag="v2.16.0", commit="27e20e8715c941909a0fabc8d9efb408936a04b1")
    depends_on("py-scikit-build-core@1.1.1:", when="@2.16:", type="build")
    depends_on("py-typing-extensions@4.15:", when="@2.16:", type=("build", "run"))
    # https://github.com/pytorch/pytorch/pull/207210
    patch(
        "https://github.com/pytorch/pytorch/commit/64cb9e7ff59fff5ef355830445d7b88e00aa79c6.patch?full_index=1",
        sha256="e5be2fada6282cf6cf9e70e85cef7d6c6547b6c2ff3edc03bd89378e0d8db044",
        when="@2.16",
    )
    # Fix the build with GCC on macOS (ambiguous uint64_t, undeclared uint, GNU ld flags)
    patch("pytorch-2.16.0-gcc-macos.patch", when="@2.16.0 platform=darwin %gcc")

    # PyTorch's cmake/Dependencies.cmake hardcodes the source of the fp16 target
    # to "/usr/include/fp16.h" when USE_SYSTEM_FP16=ON. Spack installs fp16 into
    # its own prefix instead, so CMake fails with "Cannot find source file".
    # Build against the vendored third_party/FP16 submodule (checked out by
    # Spack) instead.
    def setup_build_environment(self, env):
        super().setup_build_environment(env)
        env.set("USE_SYSTEM_FP16", "OFF")
