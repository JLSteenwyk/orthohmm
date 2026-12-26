from pathlib import Path
import subprocess
import sys

import pytest
from challenge_errors import partition


def test_standalone_replay_uses_recall_marker_definitions():
    subprocess.run([sys.executable,"-c",
            "import challenge_errors; from marker_topology import truth_path"],
            check=True,cwd=Path(__file__).parent)


def test_co_membership_is_not_the_native_set():
    a,b,c = ("a","b"),("a","c"),("b","c")
    m = dict(a=0,b=0,c=1)
    sp = dict(a=0,b=1,c=0)
    data = partition(set(),{a,b,c},{a},m,sp)
    assert data["direct"]["tp"]==1
    assert data["indirect_same"]["fp"]==1
    assert data["indirect_cross"]["fp"]==1
    with pytest.raises(ValueError):
        partition({a},{b},set(),m,sp)
    with pytest.raises(ValueError):
        partition(set(),{a,b,c},{b},m,sp)
