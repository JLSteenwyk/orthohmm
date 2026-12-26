from pathlib import Path
import subprocess
import sys
import pytest
from burst_audit import changes,fragmentation


def test_standalone_audit_import():
    subprocess.run([sys.executable,"-c","import burst_audit, marker_topology; "
                    "assert hasattr(marker_topology, 'truth_path')"],
                   cwd=Path(__file__).resolve().parent,check=True)


def test_cross_class_false_calls_and_group_effects():
    d = {r["block"]:r for r in changes({(0,1)},{(0,1),(0,2),(2,3)},
                {(0,1),(2,3)},["single","single","burst","burst"])}
    assert d["all"]["added_tp"]==1 and d["all"]["added_fp"]==1
    assert d["between"]["added_fp"]==1 and d["burst"]["added_tp"]==1
    assert fragmentation([[1,3],[0],[2]],[[1,0],[2,3]])==dict(groups=3,singletons=2,fragments=2,mergers=1)
    with pytest.raises(ValueError):
        list(changes({(0,1)},set(),{(0,1)},["single","single"]))
