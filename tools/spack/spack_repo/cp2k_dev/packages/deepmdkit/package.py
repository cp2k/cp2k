# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.deepmdkit.package import Deepmdkit as BuiltinDeepmdkit

from spack.package import *


class Deepmdkit(BuiltinDeepmdkit):
    __doc__ = BuiltinDeepmdkit.__doc__

    def cmake_args(self):
        spec = self.spec
        args = super().cmake_args()
        if spec.satisfies("+pytorch platform=darwin"):
            # Otherwise, CMake finds the PyTorch of Homebrew, if it is installed there like GCC
            torch_lib = spec["py-torch"].libs.directories[0]
            args += [
                self.define("TORCH_LIBRARY", join_path(torch_lib, "libtorch.dylib")),
                self.define("c10_LIBRARY", join_path(torch_lib, "libc10.dylib")),
            ]
            # DeePMD-kit assumes always the old C++ ABI on macOS, but GCC uses the new one
            if spec.satisfies("%gcc"):
                args.append(self.define("OP_CXX_ABI", "1"))
        return args
