#!/usr/bin/env python3

# author: Ole Schuett

import ast
import argparse
import gzip
import json
from time import time, sleep
import re
import os
import sys
from collections import Counter
import concurrent.futures
from subprocess import PIPE, STDOUT
import subprocess
import traceback
from urllib.request import urlopen, Request
from http.client import HTTPResponse
from urllib.error import HTTPError
import uuid
from difflib import unified_diff
from pathlib import Path
import shutil
from typing import cast, Iterator

SCRATCH_DIR = Path("./obj/precommit")
CACHE_FILE = SCRATCH_DIR / "cache.json"
SERVER = os.environ.get("CP2K_PRECOMMIT_SERVER", "https://precommit.cp2k.org")


# ======================================================================================
def main() -> None:
    # Parse command line arguments.
    parser = argparse.ArgumentParser(
        description="Check source code for formatting and linter problems."
    )
    parser.add_argument(
        "-a",
        "--no-cache",
        action="store_true",
        help="ignore the cache and check all files",
    )
    parser.add_argument(
        "-m",
        "--allow-modifications",
        action="store_true",
        help="allow the tools to modify files",
    )
    parser.add_argument(
        "-p",
        "--plot-file-count",
        action="store_true",
        help="enable plotting of # of files (for dashboard)",
    )
    parser.add_argument(
        "-j",
        "--num_workers",
        type=int,
        default=min(16, (os.cpu_count() or 0) + 2),
        help="number of parallel workers",
    )
    parser.add_argument(
        "--progressbar-wait",
        metavar="SECONDS",
        type=int,
        default=1,
        help="number seconds in between progressbar updates",
    )
    parser.add_argument(
        "-t",
        "--timeout",
        type=int,
        default=10,
        help="Server wait timeout in seconds",
    )
    parser.add_argument("files", metavar="FILE", nargs="*", help="files to process")
    args = parser.parse_args()

    print(  # Say hello to the server.
        f"Running precommit checks using {args.num_workers} workers and server: {SERVER} (server wait timeout: {args.timeout} seconds)"
    )
    server_hello = (
        urlopen(Request(SERVER + "/"), timeout=args.timeout).read().decode("utf8")
    )
    assert server_hello.startswith("cp2k precommit server")

    # Store candidate before changing base directory and creating scratch dir.
    file_list = [os.path.abspath(fn) for fn in args.files]
    base_dir = Path(__file__).resolve().parent.parent.parent
    os.chdir(base_dir)
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)

    # Collect candidate files.
    if not file_list:
        sys.stdout.write("Searching for files...\r")
        sys.stdout.flush()

        walk_list = []
        try:
            output = subprocess.check_output(["git", "ls-files"], encoding="utf8")
            # Skip deleted files, which are still listed if the deletion is not staged.
            for line in filter(os.path.lexists, output.split("\n")):
                dir, file = os.path.split(line)
                walk_list.append((os.path.join(".", dir), [dir], [file]))
        except Exception:
            walk_list = []
            pass

        for root, dirs, files in walk_list if walk_list else os.walk("."):
            if root.startswith("./tools/toolchain/build"):
                continue
            if root.startswith("./tools/toolchain/install"):
                continue
            if root.startswith("./tools/prettify/fprettify"):
                continue
            if root.startswith("./tools/precommit/fprettify"):
                continue
            if root.startswith("./tools/build_utils/fypp"):
                continue
            if root.startswith("./tools/minimax_tools/1_xData"):
                continue
            if root.startswith("./tools/fedora"):
                continue
            if root.startswith("./doxygen"):
                continue
            if root.startswith("./docs/_build"):
                continue
            if root.startswith("./docs/CP2K_INPUT"):
                continue
            if root.startswith("./obj"):
                continue
            if root.startswith("./lib"):
                continue
            if root.startswith("./exe"):
                continue
            if root.startswith("./regtesting"):
                continue
            if root.startswith("./spack/"):
                continue
            if root.startswith("./spack_cache"):
                continue
            if root.startswith("./build"):
                continue
            if root.startswith("./.git"):
                continue
            if "/.mypy_cache/" in root:
                continue
            file_list += [os.path.join(root, fn) for fn in files]

    # Filter symlinks, backup copies, logs, hidden, and very large files.
    file_list = [fn for fn in file_list if not os.path.islink(fn)]
    file_list = [fn for fn in file_list if not fn[-1] in ("~", "#")]
    file_list = [fn for fn in file_list if not fn.endswith(".log")]
    file_list = [fn for fn in file_list if not os.path.basename(fn).startswith(".")]

    # Sort files by size as larger ones will take longer to process.
    file_list.sort(reverse=True, key=lambda fn: os.path.getsize(fn))

    # Load cache.
    should_load_cache = CACHE_FILE.exists() and not args.no_cache
    cache = json.loads(CACHE_FILE.read_text()) if should_load_cache else {}

    # Launch async processing of files.
    futures = {}
    executor = concurrent.futures.ThreadPoolExecutor(max_workers=args.num_workers)
    for fn in file_list:
        if os.path.getmtime(fn) != cache.get(fn, -1):
            futures[fn] = executor.submit(process_file, fn, args.allow_modifications)
    num_skipped = len(file_list) - len(futures)

    # Continuously update progressbar, save cache file, and print errors.
    failed_files = set()
    while True:
        num_done = num_skipped
        for fn, f in futures.items():
            if f.done():
                num_done += 1
                if not f.exception():
                    cache[fn] = os.path.getmtime(fn)
                elif fn not in failed_files:
                    failed_files.add(fn)
                    print_box(fn, str(f.exception()))
        CACHE_FILE.write_text(json.dumps(cache))
        progressbar = "=" * int(60 * num_done / len(file_list))
        sys.stdout.write(
            f"[{progressbar:60s}] {num_done} / {len(file_list)} files processed\r"
        )
        sys.stdout.flush()
        # Fail early when only checking; modifications are better made all at once.
        give_up = not args.allow_modifications and len(failed_files) >= 10
        if num_done == len(file_list) or give_up:
            executor.shutdown(wait=False, cancel_futures=True)  # skip pending files
            break
        sleep(args.progressbar_wait)

    # Check the singular ./data/POTENTIAL file as a concatenation of the
    # *_POTENTIALS files after their (hypothetical) processing above.
    # This counts as 1 in the "CP2K-data" file type for the plotting below.
    check_POTENTIAL_consistency()

    # Optionally print the file counts by type.
    print(" " * 100)  # Clear the \r terminated progressbar line
    checked = num_done - num_skipped
    failed = len(failed_files)
    if args.plot_file_count:
        counts_by_type: Counter[str] = Counter()
        counts_by_type["CP2K-data"] = 1
        for fn, f in futures.items():
            if f.done() and not f.cancelled() and not f.exception():
                filetype = f.result()
                counts_by_type[filetype] += 1
        div = 500
        name_1 = "precommit_high"
        name_2 = "precommit_low"
        print(
            f'Plot: name="{name_1}", title="Precommit checked files (high)", ylabel="# files"'
        )
        print(
            f'Plot: name="{name_2}", title="Precommit checked files (low)", ylabel="# files"'
        )
        print(
            f'PlotPoint: name="total", plot="{name_1}", label="Total", y={checked}, yerr=0'
        )
        for filetype, count in counts_by_type.most_common():
            plot_name = name_1 if count > div else name_2
            print(
                f'PlotPoint: name="{filetype.lower()}", plot="{plot_name}", label="{filetype}", y={count}, yerr=0'
            )
        print("")

    # Print the final message.
    print(
        f"Summary: Found {len(file_list)}, "
        f"skipped {num_skipped}, "
        f"checked {checked}, "
        f"and failed {failed} files."
    )
    print("Status: " + ("FAILED" if failed_files else "OK"))
    sys.exit(len(failed_files))


# ======================================================================================
def print_box(fn: str, message: str) -> None:
    # No right border: long lines wrap at the terminal's width and remain intact.
    rule = "+" + "-" * (min(160, shutil.get_terminal_size().columns) - 1)
    print(rule)
    print(f"| {fn}")
    print(rule)
    for line in message.strip().split("\n"):
        print(f"| {line}".rstrip())
    print(rule + "\n\n")


# ======================================================================================
def process_file(fn: str, allow_modifications: bool) -> str:
    # Make a backup copy.
    basename = Path(fn).name
    orig_content = Path(fn).read_bytes()
    bak_fn = SCRATCH_DIR / f"{basename}_{time()}.bak"
    shutil.copy2(fn, bak_fn)
    filetype = "Other"  # Default filetype if no specific type is matched.

    if re.match(r".*\.(F|fypp)$", fn):
        filetype = "Fortran/Fypp"
        run_local_tool("./tools/doxify/doxify.sh", fn)
        run_format_fortran(fn)

    if re.match(r".*\.F$", fn):
        if re.search(r"(?m)^[ \t]*(?:[#$@]:|#!)|[#$@]\{", Path(fn).read_text()):
            # Do not fold generated lines: this can split identifiers that
            # Fortitude cannot parse.
            fypped_fn = SCRATCH_DIR / basename
            try:
                run_local_tool("./tools/build_utils/fypp", "-F", fn, str(fypped_fn))
                run_remote_tool("fortitude_nofix", str(fypped_fn))
            finally:
                fypped_fn.unlink(missing_ok=True)
        else:
            run_remote_tool("fortitude", fn)

    if re.match(r".*\.(c|cu|cl|h)$", fn):
        filetype = "C"
        run_remote_tool("clangformat", fn)

    if re.match(r".*\.(cc|cpp|cxx|hcc|hpp|hxx)$", fn):
        if basename in ["torch_c_api.cpp", "ace_c_api.cpp", "openpmd_c_api.cpp"]:
            # Begrudgingly tolerated for C++ code with a narrow C ABI.
            filetype = "C++"
            run_remote_tool("clangformat", fn)
        else:
            raise Exception(f"C++ is not supported.")

    if re.match(r"(.*/PACKAGE)|(.*\.py)$", fn):
        ast.parse(orig_content, filename=fn)
        if "tools/spack/spack_repo/cp2k_dev/packages" in fn:
            filetype = "Spack"
            run_remote_tool("spackformat", fn)
        else:
            filetype = "Python"
            run_remote_tool("black", fn)

    if re.match(r".*\.sh$", fn):
        filetype = "Shell"
        run_remote_tool("shfmt", fn)
        run_remote_tool("shellcheck", fn)

    if re.match(r".*\.md$", fn):
        filetype = "MarkDown"
        run_remote_tool("mdformat", fn)

    if re.match(r".*\.toml$", fn):
        filetype = "TOML"
        run_remote_tool("tombi", fn)

    if re.match(r"(.*/CMakeLists.txt)|(.*\.cmake)$", fn):
        filetype = "CMake"
        run_remote_tool("cmakeformat", fn)
        run_remote_tool("cmakelint", fn)

    if re.match(r".*/Makefile", fn):
        filetype = "Makefile"
        run_local_tool("./tools/precommit/format_makefile.py", fn)

    # Complete input files.
    if re.match(r".*\.inp$", fn):
        filetype = "CP2K-input"
        run_local_tool("./tools/precommit/format_input_file.py", fn)

    # Input snippets in the data directory.
    if re.match(r".*\.sec$", fn):
        if "data/xc_section" in fn or "data/forcefield_section" in fn:
            filetype = "CP2K-input"
            run_local_tool("./tools/precommit/format_input_file.py", fn)

    # Input snippets in the tests directory.
    exclude_sec = [
        "QS/regtest-gpw-1/blank.inc",
        "QS/regtest-gpw-1/empty.inc",
        "QS/regtest-gpw-1/inc_inc.inc",
        "QS/regtest-gpw-1/scf_param.inc",
        "Fist/regtest-11/file0.inc",
        "Fist/regtest-11/file1.inc",
        "Fist/regtest-11/file2.inc",
    ]
    if re.match(r".*?\.inc$", fn) and "tests" in fn:
        filetype = "CP2K-input"
        if not any(exclude in fn for exclude in exclude_sec):
            run_local_tool("./tools/precommit/format_input_file.py", fn)

    # Dummy filetype for plotting only.
    if re.match(r".*\.(cif|coord|crd|gro|pdb|xyz)$", fn):
        filetype = "Chemical Structure"

    run_check_file_properties(fn)

    new_content = Path(fn).read_bytes()
    if new_content == orig_content:
        bak_fn.unlink()  # remove backup

    elif not allow_modifications:
        bak_fn.replace(fn)  # restore origin content
        diff: Iterator[str]
        try:
            orig_lines = orig_content.decode("utf8").split("\n")
            new_lines = new_content.decode("utf8").split("\n")
            diff = unified_diff(orig_lines, new_lines, "before", "after", lineterm="")
        except Exception:
            diff = iter([])
        raise Exception(f"File modified:\n" + "\n".join(diff))

    return filetype


# ======================================================================================
def run_format_fortran(fn: str) -> None:
    if fn in ("./src/base/base_uses.f90", "./src/common/util.F"):
        return  # Skipping because of prettify bugs.

    # The prettify tool processes only about 1k lines of code per second.
    # Hence, setting a generous timeout as our largest file has 100k lines.
    run_local_tool("./tools/precommit/format_fortran.py", fn, timeout=600)


# ======================================================================================
def run_check_file_properties(fn: str) -> None:
    run_local_tool("./tools/precommit/check_file_properties.py", fn)


# ======================================================================================
def check_POTENTIAL_consistency() -> None:
    potential_files = [f"./data/{x}_POTENTIALS" for x in ("GTH", "HF", "NLCC", "ALL")]
    expected_content = "".join([Path(fn).read_text() for fn in potential_files])
    if Path("./data/POTENTIAL").read_text() != expected_content:
        raise Exception("The data files are out of sync - please run `make data`.")


# ======================================================================================
def run_local_tool(*cmd: str, timeout: int = 30) -> None:
    p = subprocess.run(cmd, timeout=timeout, stdout=PIPE, stderr=STDOUT)
    if p.returncode != 0:
        raise Exception(p.stdout.decode("utf8"))


# ======================================================================================
def run_remote_tool(tool: str, fn: str) -> None:
    if os.path.getsize(fn) > 2**20:
        return  # skip files that are larger than 1MiB

    url = f"{SERVER}/{tool}"
    r = http_post(url, fn)
    body = r.read()
    r.close()
    if r.headers.get("Content-Encoding") == "gzip":
        body = gzip.decompress(body)

    if r.status == 304:
        pass  # file not modified
    elif r.status == 200:
        Path(fn).write_bytes(body)
    else:
        raise Exception(body.decode("utf8"))  # something went wrong


# ======================================================================================
def http_post(url: str, fn: str) -> HTTPResponse:
    # This would be so much easier with the Requests library where it'd be a one-liner:
    #    return requests.post(url, files={Path(fn).name: Path(fn).read_bytes()})

    boundary = uuid.uuid1().hex
    name = Path(fn).name
    data = gzip.compress(
        b"".join(
            [
                f"--{boundary}\r\nContent-Disposition: ".encode("utf8"),
                f'form-data; name="{name}"; filename="{name}"\r\n\r\n'.encode("utf8"),
                Path(fn).read_bytes(),
                f"\r\n--{boundary}--\r\n".encode("utf8"),
            ]
        )
    )
    headers = {
        "Accept-Encoding": "gzip",
        "Content-Encoding": "gzip",
        "Content-Length": f"{len(data)}",
        "Content-Type": f"multipart/form-data; boundary={boundary}",
    }
    try:
        response = urlopen(Request(url, data=data, headers=headers), timeout=60)
        return cast(HTTPResponse, response)
    except HTTPError as err:
        # HTTPError has .status and .read() just like a normal HTTPResponse.
        return cast(HTTPResponse, err)


# ======================================================================================
if __name__ == "__main__":
    main()

# EOF
