# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.libfabric.package import Libfabric as BuiltinLibfabric

from spack.package import *


class Libfabric(BuiltinLibfabric):
    # Backport of https://github.com/spack/spack-packages/pull/8556 (remove when available)
    version("2.8.0", sha256="5de7687d2d097bcb79b7520d34cf5ebc111aa4b36e37c4266cbbd73750f39951")
