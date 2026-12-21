"""Exercise the same import order as a standalone transfer replay."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import orthohmm


class TransferImports(unittest.TestCase):
    def test_replay_respects_selected_application_build(self):
        with TemporaryDirectory() as tmp:
            # Use a different package path without copying a full native build.
            package = Path(tmp)/"orthohmm"
            package.symlink_to(Path(orthohmm.__file__).resolve().parent, target_is_directory=True)
            tools = Path(__file__).resolve().parent
            env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(package.parent),
                       str(tools.parents[1]), os.environ.get("PYTHONPATH", "")]))
            for script in ("replay_ygob", "replay_three", "replay_qfo", "protected_markers"):
                with self.subTest(script=script):
                    cmd = f"import {script}; from replay_qfo import phy; print(phy.__file__)"
                    result = subprocess.check_output([sys.executable, "-c", cmd],
                                                     env=env, cwd=tools, text=True)
                    self.assertEqual(Path(result.strip()).parent, package)
