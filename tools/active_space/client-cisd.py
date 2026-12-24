#!/usr/bin/env python3
"""Restricted CI with single and double excitations in the CP2K active orbitals."""

import argparse

from embedding import check_positive, connect, socket_options, validate


def prepare(eri, nelec, args):
    from vibe_ci import truncated_ci

    def solve(h1):
        result = truncated_ci(h1, eri, nelec)
        validate(result, h1, eri, nelec, args, "CISD")
        return result, {}

    return solve


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    socket_options(parser)
    parser.add_argument("--backend", choices=("vibe",), default="vibe")
    args = parser.parse_args(argv)
    check_positive(parser, args)
    return args


if __name__ == "__main__":
    connect(parse_args(), prepare)
