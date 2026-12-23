# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.packages.deepmdkit.package import Deepmdkit as BuiltinDeepmdkit

from spack.package import *


class Deepmdkit(BuiltinDeepmdkit):
    # Backport of https://github.com/spack/spack-packages/pull/8614 (remove when available)
    version("3.2.1", sha256="feb64c0f1253ee5255edf9290337d6c00377beddac5567af879a4d789beb0237")
