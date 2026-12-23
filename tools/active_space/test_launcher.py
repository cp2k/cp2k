"""Process and argument handling for the active-space launcher."""

import importlib
import io
import sys
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import patch

launcher = importlib.import_module("run-embedding")


class TestLauncher(unittest.TestCase):
    def test_commands(self):
        with patch.object(launcher, "run") as run:
            launcher.main(
                [
                    "--client",
                    "fci",
                    "--uhf",
                    "--socket",
                    "test.sock",
                    "--",
                    "mpiexec",
                    "-n",
                    "2",
                    "cp2k.psmp",
                    "-i",
                    "test input.inp",
                ]
            )
            server, client = run.call_args.args
            self.assertEqual(
                server, ["mpiexec", "-n", "2", "cp2k.psmp", "-i", "test input.inp"]
            )
            self.assertEqual(Path(client[1]).name, "client-fci.py")
            self.assertEqual(client[2:], ["--socket", "test.sock", "--uhf"])

    def test_external_command(self):
        # An external program may use the same option names as the launcher.
        client = ["other python", "solver.py", "--client", "--socket", "a b.sock"]
        server = ["cp2k.psmp", "-i", "test.inp"]
        with patch.object(launcher, "run") as run:
            launcher.main(
                ["--socket", "a b.sock", "--client-command", *client, "--", *server]
            )
            run.assert_called_once_with(server, client)

    def test_invalid_command(self):
        for args in (
            ["--client-command"],
            ["--client", "fci", "--client-command", "solver"],
        ):
            with self.subTest(args=args), redirect_stderr(
                io.StringIO()
            ), self.assertRaises(SystemExit):
                launcher.main([*args, "--", "cp2k.psmp"])

    def test_existing_path(self):
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            launcher.main(["--client", "vqe", "--socket", __file__, "--", "cp2k.psmp"])

    def test_failed_peer(self):
        wait = [sys.executable, "-c", "import time; time.sleep(20)"]
        fail = [sys.executable, "-c", "raise SystemExit(13)"]
        self.assertEqual(launcher.run(wait, fail), 13)
        self.assertEqual(launcher.run(fail, wait), 13)
