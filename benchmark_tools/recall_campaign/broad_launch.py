"""Launch the locked R704/705 driver with the intended Slurm CPU binding."""
import sys
from unittest.mock import patch

import broad_cli
from broad_cli import cli


def launch(name,i,stamp):
    # R702 refers to founder_controls.sim; the helper is under its cli module.
    # Bind only the missing name, retaining the signed R702 driver and inputs.
    if hasattr(cli.cli,"sim") or cli.cli.cli is not broad_cli.peer.sim:
        raise RuntimeError("Unexpected CLI imports")
    with patch.object(cli.cli,"sim",cli.cli.cli.sim,create=True):
        return broad_cli.run(name,i,stamp)


if __name__=="__main__":
    launch(sys.argv[1],int(sys.argv[2]),sys.argv[3])
