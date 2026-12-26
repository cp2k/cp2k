# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.libwignernj.package import Libwignernj as BuiltinLibwignernj

from spack.package import *


class Libwignernj(BuiltinLibwignernj):
    # Backport of https://github.com/spack/spack-packages/pull/8653 (remove when available)
    version("0.9.0", sha256="0a5d1d0470ae9412669b484945efed5bdc4be2015f5d5388ea35e1e1c42cb683")
