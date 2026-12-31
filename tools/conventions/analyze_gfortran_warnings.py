#!/usr/bin/env python3

# author: Ole Schuett

import argparse
import ast
import io
import re
import sys
from argparse import RawTextHelpFormatter  # enable newline
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from os import path

blas_re = re.compile(
    r"[SDCZ]"
    r"(ROTG|ROTMG|ROT|ROTM|SWAP|SCAL|COPY|AXPY|DOT|DOTU|DOTC"  # level 1
    r"|GEMV|GBMV|HEMV|HBMV|HPMV|SYMV|SBMV|SPMV|TRMV|TBMV|TPMV|TRSV"  # level 2
    r"|TBSV|TPSV|GER|GERU|GERC|HER|HPR|HER2|HPR2|SYR|SPR|SYR2|SPR2"
    r"|GEMM|SYMM|HEMM|SYRK|HERK|SYR2K|HER2K|TRMM|TRSM"  # level 3
    r"|LANGE|LARNV|LAMCH|NRM2|CNRM2|ZNRM2|DSCAL)"
)  # aux

lapack_re = re.compile(
    r"ILAENV|DLAE2|"
    r"([SDCZ]" + r"(BD|DI|GB|GE|GG|GT|HB|HE|HG|HP|HS|OP"
    r"|OR|PB|PO|PP|PT|SB|SP|ST|SY|TB|TG|TP|TR|TZ|UN|UP)"
    r"(BAK|BAL|BRD|CON|EBZ|EDC|EIN|EQR|EGR|EQU|EQZ|ERF|EVC"
    r"|EXC|GBR|GHR|GLQ|GQL|GQR|GRQ|GST|GTR|HRD|LQF|MBR|MHR"
    r"|MLQ|MQL|MQR|MRQ|MRZ|MTR|QLF|QPF|QRF|RFS|RQF|RZF|SDC"
    r"|SEN|SJA|SNA|SQR|SVP|SYL|TRD|TRF|TRI|TRS"
    r"|SDD|ES|EV|GV|SV|BS2D|BR2D|LS))"
)

blacs_re = re.compile(r"BLACS_.*|IGSUM2D")

scalapack_re = re.compile(
    r"DESCINIT|NUMROC|INFOG2L|INDXG2L|INDXG2P|INDXL2G|PILAENV|ICEIL|"
    r"(P[SDCZ]"
    r"(ROT|COPY|"
    r"LA(CPY|NGE|TRA)|"
    r"(AX|DB|DT|GB|GE|GG|HE|OR|PB|PO|PT|ST|SY|TR|TZ|UN)"
    r"(MR2D|MM|ADD|ANU|ANC|TRI|LS|EV|EVD|EVX|GVX|SVD|BRD|CON|EBZ|EDC|EIN|EQU|"
    r"EVC|GBR|GHR|GLQ|GQL|GQR|GRQ|GST|HRD|LQF|MBR|MHR|MLQ|MQL|"
    r"MQR|MRQ|MRZ|MTR|QLF|QPF|QRF|RFS|RQF|RZF|TRD|TRF|TRI|TRS|"
    r"PY|SM|AN|RK)))"
)

fftw_re = re.compile(r"DFFTW_.*")

mpi_re = re.compile(r"MPI_.*")

warning_re = re.compile(r".*[Ww]arning: (.*)")

IGNORED_WARNINGS = (
    "-Wrealloc-lhs",
    "-Wdo-subscript",
    "-Winteger-division",
    "-Wmaybe-uninitialized",
    "-Wdeprecated-openmp",  # 'masked' requires OpenMP 5.1, but the baseline is OpenMP 4.5
    "-Wfunction-elimination",
    "-Wunused-function",
    "Creating array temporary",
    "quality comparison",
    "Removing call to function",
    "Conversion from",
    "Non-significant digits in 'REAL(8)'",
    "POINTER-valued function appears on right-hand side",
    "style of line directive is a GCC extension",
)


# ======================================================================================
def check_warnings(fhandle):
    loc = loc_short = ""

    for line in fhandle:
        line = line.rstrip("\n")

        if not line:
            continue

        # line directives issues by gcc directly
        # we ignore non-absolute paths, because they point to indermediate fypp output
        if line.startswith("/") and line.endswith(":"):
            loc = line.rsplit(":")[0].strip()
            loc_short = path.basename(loc)
            if not path.exists(loc):
                return  # source file gone - skipping
            continue

        # fypp line directives that leaked through as part of warning messages
        if line.startswith(' # 1 "'):
            loc = line.split()[2].strip('"')
            loc_short = path.basename(loc)
            if not path.exists(loc):
                return  # source file gone - skipping
            continue

        if loc.endswith("include/fftw3.f"):
            continue  # an external file

        m = warning_re.match(line)
        if not m:
            continue  # we are only looking for warnings
        warning = m.group(1)

        warning = re.sub(r"[‘’]", "'", warning)  # replace unicode apostrophes
        warning = re.sub(r"'\d+'", "*", warning)  # replace numbers with *

        if any(iw in warning for iw in IGNORED_WARNINGS):
            continue

        if ("CHARACTER expression" in warning) and ("truncated" in warning):
            continue

        if "called with an implicit interface" in warning:
            parts = warning.split()
            assert parts[0] == "Procedure"
            routine = parts[1].strip("'").upper()
            if blas_re.match(routine) or lapack_re.match(routine):
                continue  # Calls to BLAS and LAPACK are allowed everywhere.
            if blacs_re.match(routine) and "src/fm/" in loc:
                continue  # Calls to BLACS are only allowed from the fm package.
            if scalapack_re.match(routine) and "src/fm/" in loc:
                continue  # Calls to ScaLAPACK are only allowed from the fm package.
            if fftw_re.match(routine) and "src/pw/fft/" in loc:
                continue  # Calls to FFTW are only allowed from the pw/fft package.
            if mpi_re.match(routine) and "src/mpiwrap/" in loc:
                continue  # Calls to MPI are only allowed from the mpiwrap package.

        if ".lbound' is used uninitialized" in warning:
            continue
        if ".ubound' is used uninitialized" in warning:
            continue
        if ".offset' is used uninitialized" in warning:
            continue
        if ".stride' is used uninitialized" in warning:
            continue

        # ok this warning we should handle
        print("%s: %s" % (loc_short, warning))


# ======================================================================================
def process_file(fn: str) -> str:
    output = io.StringIO()
    with open(fn, encoding="utf8") as fhandle, redirect_stdout(output):
        check_warnings(fhandle)
    return output.getvalue()


# ======================================================================================
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Checks given stderr output files from gfortran for violations of the coding conventions",
        epilog="""\
For generating the warn-files run gfortran with all warning flags and redirect the output to a file.
This can be achieved by putting
    FCLOGPIPE   = 2>&1 | tee $(notdir $<).warn
in the cp2k arch-file.
""",
        formatter_class=RawTextHelpFormatter,
    )
    parser.add_argument(
        "files",
        metavar="<warn-file>",
        type=str,
        nargs="+",
        help="files containing the compiler warnings",
    )
    parser.add_argument(
        "-j",
        "--jobs",
        type=int,
        default=1,
        help="number of worker processes (0: auto, default: 1)",
    )
    args = parser.parse_args()

    if args.jobs < 0:
        parser.error("--jobs must be non-negative")

    if args.jobs == 1 or len(args.files) == 1:
        for fn in args.files:
            with open(fn, encoding="utf8") as fhandle:
                check_warnings(fhandle)
    else:
        max_workers = None if args.jobs == 0 else min(args.jobs, len(args.files))
        with ProcessPoolExecutor(max_workers=max_workers) as executor:
            for output in executor.map(process_file, args.files):
                sys.stdout.write(output)

# EOF
