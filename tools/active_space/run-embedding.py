#!/usr/bin/env python3
"""Run CP2K with one external active-space client in the same directory."""

import argparse
import os
import signal
import subprocess
import sys
import time
from pathlib import Path


def run(command, client_command):
    children = []
    try:
        for argv in (command, client_command):
            children.append(subprocess.Popen(argv, start_new_session=True))
        server, client = children
        while server.poll() is None and client.poll() is None:
            time.sleep(0.1)
        # Either side may still have work to do after a successful QUIT.
        if server.returncode or client.returncode:
            return server.returncode or client.returncode
        return server.wait() or client.wait()
    finally:
        # A failed client can leave CP2K blocked in accept/read, or vice versa.
        for child in children:
            if child.poll() is None:
                os.killpg(child.pid, signal.SIGTERM)
                try:
                    child.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    os.killpg(child.pid, signal.SIGKILL)
                    child.wait()


def main(argv):
    parser = argparse.ArgumentParser(
        description=__doc__,
        usage="%(prog)s [--socket PATH] (--client NAME | --client-command PROGRAM) [ARGS ...] -- CP2K [ARGS ...]",
        allow_abbrev=False,
    )
    clients = parser.add_mutually_exclusive_group(required=True)
    clients.add_argument(
        "--client", choices=("sci", "sqd", "fci", "vqe", "cisd", "pybest", "dmrg")
    )
    clients.add_argument(
        "--client-command",
        nargs=argparse.REMAINDER,
        help="Run an external client with all arguments up to --, without a shell",
    )
    parser.add_argument(
        "--socket",
        default="embedding_socket",
        help="Unix socket matching CP2K SOCKET/HOST",
    )
    split = argv.index("--") if "--" in argv else len(argv)
    args, options = parser.parse_known_args(argv[:split])
    command = argv[split + 1 :]
    if not command:
        parser.error("Provide the CP2K command after --")
    if os.path.lexists(args.socket):
        parser.error(f"Socket path already exists: {args.socket}")
    if args.client_command is not None:
        if not args.client_command or options:
            parser.error("Provide the complete client command after --client-command")
        return run(command, args.client_command)
    script = Path(__file__).with_name(f"client-{args.client}.py")
    return run(
        command, [sys.executable, str(script), "--socket", args.socket, *options]
    )


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(128 + signal.SIGTERM))
    sys.exit(main(sys.argv[1:]))
