#!/usr/bin/env python3

# author: Ole Schuett

# Save gfortran's -fdump-fortran-original output as .ast.gz and stderr as .warn.
# To use it pass the following argument to CMake:
#   -DCMAKE_Fortran_COMPILER_LAUNCHER="redirect_gfortran_output.py"

import gzip
import shutil
import sys
import os.path
import subprocess


# ======================================================================================
def main() -> None:
    assert sys.argv[-2] == "-o" and sys.argv[-1].endswith(".o")
    stem = os.path.basename(sys.argv[-1][:-2])
    ast_fn, warn_fn = f"{stem}.ast.gz", f"{stem}.warn"
    with gzip.open(ast_fn, "wb", compresslevel=1) as stdout, open(
        warn_fn, "w"
    ) as stderr:
        with subprocess.Popen(
            sys.argv[1:], stdout=subprocess.PIPE, stderr=stderr
        ) as proc:
            assert proc.stdout is not None
            shutil.copyfileobj(proc.stdout, stdout)

    if proc.returncode != 0:
        sys.stderr.write(open(warn_fn, "r").read())

    sys.exit(proc.returncode)


# ======================================================================================
main()

# EOF
