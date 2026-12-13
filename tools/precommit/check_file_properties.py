#!/usr/bin/env python3

# author: Ole Schuett & Tiziano Müller

import argparse
import os
import pathlib
import re
import subprocess
import sys
from datetime import datetime, timezone
from functools import lru_cache
import itertools
from typing import Tuple, List, Optional, TypeVar, Iterable

T = TypeVar("T")

# We assume this script is in tools/precommit/
CP2K_DIR = pathlib.Path(__file__).resolve().parents[2]

FLAG_EXCEPTIONS = (
    r"\$\{.+\}\$",
    r"__.+__",
    r"__has_.+",
    r"_M_.+",
    r"__ARM_ARCH",
    r"__ARM_FEATURE_.+",
    r"CUDA_VERSION",
    r"DBM_.+",
    r"OPENMP_TRACE_.+",
    r"OPENCL_.+",
    r"ACC_OPENCL_.+",
    r"FD_DEBUG",
    r"GRID_DO_COLLOCATE",
    r"GRID_GPU.*_H",
    r"GRID_SEP_.+",
    r"INTEL_MKL_VERSION",
    r"LIBINT2_MAX_AM_eri",
    r"LIBINT2?_(?:ACCUM_INTS|CONTRACTED_INTS|FLOP_COUNT|MAX_VECLEN|PROFILE)$",
    r"CP2K_LIBINT_IMAGE_CONTRACTION$",
    r"LIBGRPP",
    r"M_",
    r"XC_MAJOR_VERSION",
    r"XC_MINOR_VERSION",
    r"M_PI",
    r"FTN_NO_DEFAULT_INIT",
    r"_OPENMP",
    r"__COMPILE_ARCH",
    r"__COMPILE_DATE",
    r"__COMPILE_HOST",
    r"__COMPILE_REVISION",
    r"__CRAY_PM_FAKE_ENERGY",
    r"__DATA_DIR",
    r"__INTEL_LLVM_COMPILER",
    r"__INTEL_COMPILER",
    r"OFFLOAD_BUFFER_MEMPOOL",
    r"OFFLOAD_MEMPOOL_.+",
    r"OFFLOAD_CHECK",
    r"__OFFLOAD_CUDA",
    r"__OFFLOAD_HIP",
    r"__PILAENV_BLOCKSIZE",
    r"__T_C_G0",
    r"__YUKAWA",
    r"__cplusplus",
    r"HIP_VERSION",
    r"LIBXSMM_GEMM_PREFETCH_NONE",
    r"LIBXSMM_.*VERSION_MAJOR",
    r"LIBXSMM_.*VERSION_MINOR",
    r"LIBXSMM_.*VERSION_UPDATE",
    r"LIBXSMM_.*VERSION_PATCH",
    r"LIBXSMM_VERSION_NUMBER",
    r"LIBXSMM_VERSION2",
    r"LIBXSMM_VERSION3",
    r"LIBXSMM_VERSION4",
    r"LIBGRPP_.+",
    r"TEST_LIBGRPP_.+",
    r"__LIBXSMM2",
    r"CPVERSION",
    r"_WIN32",
    r"OPENPMDAPI_VERSION_GE",
    r"openPMD_HAVE_MPI",
    # TODO: Add CMake support for the following flags or remove the corresponding code.
    # See also https://github.com/cp2k/cp2k/issues/4611
    r"__NO_SOCKETS",
    r"__SCALAPACK_NO_WA",
    r"__STATM_RESIDENT",
    r"__STATM_TOTAL",
)

FLAG_EXCEPTIONS_RE = re.compile(r"|".join(FLAG_EXCEPTIONS))
PORTABLE_FILENAME_RE = re.compile(r"^[a-zA-Z0-9._/#~=+-]*$")
HAS_RE = re.compile(r"\b__has_\w+\s*\([^)]*\)")  # e.g., __has_include(<file>)
OP_RE = re.compile(r"[\\|()!&><=*/+-]")
NUM_RE = re.compile(r"[0-9]+[ulUL]*")
NO_DEFAULT_PATH_RE = re.compile(r"\bNO_DEFAULT_PATH\b")
CP2K_FLAGS_RE = re.compile(
    r"FUNCTION cp2k_flags\(\)(.*)END FUNCTION cp2k_flags", re.DOTALL
)
CMAKE_OPTION_RE = re.compile(r"option\(\s*(\w+)", re.DOTALL)
STR_END_NOSPACE_RE = re.compile(r'[^ ]"\s*//\s*&')
STR_BEGIN_NOSPACE_RE = re.compile(r'^\s*"[^ ]')
STR_END_SPACE_RE = re.compile(r' "\s*//\s*&')
STR_BEGIN_SPACE_RE = re.compile(r'^\s*" ')
C_COMMENTS_AND_LITERALS_RE = re.compile(
    r'R"(?P<delimiter>[^\s()\\]{0,16})\(.*?\)(?P=delimiter)"'
    r'|"(?:\\.|[^"\\])*"'
    r"|(?<!\w)(?:u8|[LuU])?'(?:\\.|[^'\\\n])+'"
    r"|//(?:\\\n|[^\n])*|/\*.*?\*/",
    re.DOTALL,
)
C_ASSERT_RE = re.compile(r"\bassert(?:\s|\\\n)*\(")


BANNER_F = """\
!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-{:d} CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: {:s}                                                      !
!--------------------------------------------------------------------------------------------------!
"""

BANNER_SHELL = """\
#!-------------------------------------------------------------------------------------------------!
#!   CP2K: A general program to perform molecular dynamics simulations                             !
#!   Copyright 2000-{:d} CP2K developers group <https://cp2k.org>                                  !
#!                                                                                                 !
#!   SPDX-License-Identifier: {:s}                                                     !
#!-------------------------------------------------------------------------------------------------!
"""

BANNER_C = """\
/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-{:d} CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: {:s}                                 */
/*----------------------------------------------------------------------------*/
"""


C_EXTENSIONS = (".c", ".cu", ".cpp", ".cc", ".h", ".hpp")

# Non-GPL licenses (directory, file, basename, or generally "startswith")
BSD_PATHS = (
    "src/base/cp_assert.h",
    "src/base/openmp_trace.c",
    "src/mpiwrap/cp_mpi.",
    "src/mpiwrap/cp_mpi_serial.h",
    "src/offload/",
    "src/grid/",
    "src/dbm/",
    "src/fft/fft_api",
    "src/fft/fft_key.h",
    "src/fft/fft_lib",
    "src/fft/fft_timer",
    "src/fft/fft_unittest",
    "src/fft/fft_utils.h",
    "src/fft/gpu/",
    "src/fft/LICENSE",
)
MIT_PATHS = ("src/grpp/",)

# Redistributed data that is not covered by the CP2K source licenses. Every file
# below these paths (except the LICENSE file itself) must declare its license
# through an SPDX identifier near the top.
CC_BY_SA_PATHS = ("data/NNP/NaClaq-cnnp/",)


@lru_cache(maxsize=None)
def get_src_cmakelists_txt() -> str:
    return "\n".join(
        (CP2K_DIR / fn).read_text(encoding="utf8")
        for fn in [
            "src/CMakeLists.txt",
            "cmake/CompilerConfiguration.cmake",
            "CMakePresets.json",
        ]
    )


@lru_cache(maxsize=None)
def get_build_docs() -> str:
    files = list((CP2K_DIR / "docs/technologies").glob("**/*.md"))
    files.append(CP2K_DIR / "docs/getting-started/build-from-source.md")
    return "\n".join(fn.read_text(encoding="utf8") for fn in files)


@lru_cache(maxsize=None)
def get_flags_src() -> str:
    cp2k_info = (CP2K_DIR / "src/cp2k_info.F").read_text(encoding="utf8")
    match = CP2K_FLAGS_RE.search(cp2k_info)
    assert match
    return match.group(1)


@lru_cache(maxsize=None)
def get_bibliography_dois() -> List[str]:
    bib = (CP2K_DIR / "src/common/bibliography.F").read_text(encoding="utf8")
    matches = re.findall(r'doi="([^"]+)"', bib, flags=re.IGNORECASE)
    assert len(matches) > 260 and "10.1016/j.cpc.2004.12.014" in matches
    return matches


def git_file_mode(path: pathlib.Path) -> Optional[str]:
    """Mode of a file in Git's index, or None if untracked or not in a repository."""
    try:
        output = subprocess.run(
            ["git", "ls-files", "--stage", "--", path.name],
            cwd=path.parent,
            capture_output=True,
            encoding="utf8",
            check=True,
        ).stdout
    except (OSError, subprocess.CalledProcessError):
        return None
    return output.split(maxsplit=1)[0] if output else None


def is_executable(path: pathlib.Path) -> bool:
    """Executable as recorded by Git, which can differ from the file system's mode,
    e.g., on a Windows drive where files without stored permissions look executable.
    """
    mode = git_file_mode(path)
    return mode == "100755" if mode else os.access(path, os.X_OK)


def check_file(path: pathlib.Path) -> List[str]:
    """
    Check the given source file for convention violations, like:

    - correct copyright headers
    - undocumented preprocessor flags
    - stray unicode characters
    """
    warnings: List[str] = []

    fn_ext = path.suffix
    abspath = path.resolve()
    basefn = path.name

    if not PORTABLE_FILENAME_RE.match(str(path)):
        warnings += [f"Filename '{path}' not portable"]

    if not abspath.exists():
        return warnings  # skip broken symlinks

    raw_content = abspath.read_bytes()

    if b"\0" in raw_content:
        return warnings  # skip binary files

    content = raw_content.decode("utf8")
    if "\r\n" in content:
        warnings += [f"{path}: contains DOS linebreaks"]

    if (
        fn_ext not in (".pot", ".patch", ".mdp")
        and basefn != "Makefile"
        and "\t" in content
    ):
        warnings += [f"{path}: contains tab character"]

    # An xyz file for chemical structure starts with an integer number
    # of atoms on the first line, whether single- or multi-framed.
    if fn_ext == ".xyz":
        first_line = content.split("\n")[0]
        if not re.match(r"^\s*\d+$", first_line):
            warnings += [
                f"{path}: XYZ file does not start with number of atoms on first line"
            ]

    if fn_ext == ".cu" and "#if defined(_OMP_H)\n#error" not in content:
        warnings += [f"{path}: misses check against OpenMP usage"]

    if fn_ext in C_EXTENSIONS and "assert" in content:
        code = C_COMMENTS_AND_LITERALS_RE.sub(
            lambda match: " " + "\n" * match[0].count("\n"), content
        )
        for match in C_ASSERT_RE.finditer(code):
            line_number = code.count("\n", 0, match.start()) + 1
            warnings.append(
                f"{path}:{line_number}: Please use cp_assert() for runtime assertions"
            )

    # Check spaces in Fortran multi-line strings.
    if fn_ext == ".F":
        for i, (a, b) in enumerate(pairwise(content.split("\n"))):
            if STR_END_NOSPACE_RE.search(a) and STR_BEGIN_NOSPACE_RE.search(b):
                warnings += [f"{path}:{i+1} Missing space in multi-line string"]
            if STR_END_SPACE_RE.search(a) and STR_BEGIN_SPACE_RE.search(b):
                warnings += [f"{path}:{i+1} Double space in multi-line string"]

    # Check CPASSERT(.FALSE.) and empty CPABORT() messages
    suppress_cpabort = ["semi_empirical_int_debug.F"]
    if fn_ext == ".F" and basefn not in suppress_cpabort:
        if "CPASSERT(.FALSE.)" in content:
            warnings += [
                f"{path}: Found CPASSERT(.FALSE.) - please use CPABORT() with messages"
            ]
        if "CPABORT('')" in content or 'CPABORT("")' in content:
            warnings += [
                f"{path}: Found CPABORT() with empty message - please fill in the reason"
            ]

    # check banner
    year = datetime.now(timezone.utc).year
    bsd_licensed = any(str(path).startswith(p) for p in BSD_PATHS)
    mit_licensed = any(str(path).startswith(p) for p in MIT_PATHS)
    if bsd_licensed:
        spdx = "BSD-3-Clause    "
    elif mit_licensed:
        spdx = "MIT             "
    else:
        spdx = "GPL-2.0-or-later"

    if fn_ext == ".F" and not content.startswith(BANNER_F.format(year, spdx)):
        warnings += [f"{path}: Copyright banner malformed"]
    if fn_ext == ".fypp" and not content.startswith(BANNER_SHELL.format(year, spdx)):
        warnings += [f"{path}: Copyright banner malformed"]
    if fn_ext == ".cmake" or path.name == "CMakeLists.txt":
        if not content.startswith(BANNER_SHELL.format(year, spdx)):
            warnings += [f"{path}: Copyright banner malformed"]
    if fn_ext in C_EXTENSIONS and not content.startswith(BANNER_C.format(year, spdx)):
        warnings += [f"{path}: Copyright banner malformed"]
    if path.name == "LICENSE" and bsd_licensed and f"2000-{year}" not in content:
        warnings += [f"{path}: Copyright banner malformed"]
    if any(str(path).startswith(p) for p in CC_BY_SA_PATHS) and path.name != "LICENSE":
        head = "\n".join(content.split("\n")[:8])
        if "SPDX-License-Identifier: CC-BY-SA-4.0" not in head:
            warnings += [f"{path}: Missing SPDX-License-Identifier: CC-BY-SA-4.0"]
    if path.name == "cp2k_info.F" and f'cp2k_year = "{year}"' not in content:
        warnings += [f"{path}: Wrong year."]

    # check shebang
    PY_SHEBANG = "#!/usr/bin/env python3"
    if (
        fn_ext == ".py"
        and not content.startswith(f"{PY_SHEBANG}\n")
        and is_executable(abspath)
    ):
        warnings += [f"{path}: Wrong shebang, please use '{PY_SHEBANG}'"]

    # find all flags
    flags = set()
    line_continuation = False
    for line in content.splitlines():
        line = line.lstrip()

        if not line_continuation:
            if not line or line[0] != "#":
                continue
            if line.split()[0] not in ("#if", "#ifdef", "#ifndef", "#elif"):
                continue

        line = line.split("/*", 1)[0]  # C comment
        line = line.split("//", 1)[0]  # C++ comment
        line_continuation = line.rstrip().endswith("\\")
        line = HAS_RE.sub(" ", line)
        line = OP_RE.sub(" ", line)
        line = line.replace("defined", " ")

        for word in line.split()[1:]:
            if NUM_RE.match(word):
                continue  # skip numbers

            if fn_ext in (".h", ".hpp") and word == basefn.upper().replace(".", "_"):
                continue  # ignore aptly named inclusion guards
            flags.add(word)

    flags = {flag for flag in flags if not FLAG_EXCEPTIONS_RE.match(flag)}

    for flag in sorted(flags):
        if fn_ext == ".pov":  # POV-Ray scene directives are not C preprocessor flags.
            continue
        if fn_ext == ".cl":  # usually compiled at RT (no direct user-control)
            continue
        if flag == "_OMP_H" and fn_ext == ".cu":
            continue
        if flag == "FLEXIBLE" and fn_ext == ".top":  # GROMACS top file
            continue
        if flag == "NDEBUG":
            warnings += [f"{path}: Flag '{flag}' is not allowed"]
            continue
        if flag not in get_src_cmakelists_txt():
            warnings += [
                f"{path}: Flag '{flag}' not mentioned in src/CMakeLists.txt, cmake/CompilerConfiguration.cmake, or CMakePresets.json"
            ]
        if flag not in get_flags_src():
            warnings += [f"{path}: Flag '{flag}' not mentioned in cp2k_flags()"]

    if "cmake" in str(path).lower():
        options = CMAKE_OPTION_RE.findall(content)
        for opt in options:
            if opt not in get_build_docs():
                warnings += [
                    f"{path}: CMake option {opt} not mentioned in docs/technologies section nor build-from-source.md"
                ]

    # NO_DEFAULT_PATH disables searching CMAKE_PREFIX_PATH and other default
    # locations, which breaks Spack, system-package, and HPC-module installs
    # unless every possible layout is hand-enumerated in PATHS/HINTS - don't use it.
    if (
        fn_ext == ".cmake" or path.name == "CMakeLists.txt"
    ) and NO_DEFAULT_PATH_RE.search(content):
        warnings += [f"{path}: Found NO_DEFAULT_PATH, please remove it"]

    # Check for DOIs that could be a bibliography reference.
    if re.match(r"docs/[^/]+/.*\.md", str(path)) and "docs/CP2K_INPUT" not in str(path):
        for line in content.splitlines():
            for doi in get_bibliography_dois():
                if doi.lower() in line:
                    warnings += [f"{path}: Please replace doi:{doi} with biblio ref."]

    return warnings


# ======================================================================================
def pairwise(iterable: Iterable[T]) -> Iterable[Tuple[T, T]]:
    """itertools.pairwise is not available before Python 3.10."""
    # pairwise('ABCDEFG') --> AB BC CD DE EF FG
    a, b = itertools.tee(iterable)
    next(b, None)
    return zip(a, b)


# ======================================================================================
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Check the given FILENAME for conventions"
    )
    parser.add_argument("files", metavar="FILENAME", type=pathlib.Path, nargs="+")

    args = parser.parse_args()

    all_warnings = []

    for fpath in args.files:
        all_warnings += check_file(fpath)

    for warning in all_warnings:
        print(warning)

    if all_warnings:
        sys.exit(1)
