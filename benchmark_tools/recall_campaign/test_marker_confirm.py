import subprocess
import sys
from pathlib import Path

import pytest
from marker_confirm import use_mask


def test_isolated_import():
    subprocess.run([sys.executable,"-c","import marker_confirm"],cwd=Path(__file__).resolve().parent,
                   check=True)


def test_strict_success_never_replaced():
    rule = dict(policy="mask",minimum_cut=3,admissible=True)
    assert use_mask("no_eligible_markers",rule)
    assert not use_mask("no_connected_markers",dict(rule,minimum_cut=2,admissible=False))
    assert not use_mask("complete")
    for status,option in (("no_eligible_markers",dict(rule,minimum_cut=2)),("other",rule),
                          ("complete",rule),("no_connected_markers",None)):
        with pytest.raises(ValueError):
            use_mask(status,option)
