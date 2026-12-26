import sys
from pathlib import Path

import pytest
from partial_challenge import adapt
from partial_child import select


def test_one_source_per_marker():
    cases = [("A",("a","b","c")),("B",("d","e"))]
    owners = dict(a=0,b=1,c=1,d=1,e=2)
    result = select([["a","c"],["e","d"]],cases,owners,range(3))
    assert result==[("Strict00000",("a","c")),("Strict00001",("d","e"))]
    for m in ([["a","b","c"],["d","e"]],[["a","e"],["d","b"]],[["a","c"]],
              [["a","b"],["a","c"],["d","e"]]):
        with pytest.raises(ValueError):
            select(m,cases,owners,range(3))


def test_intervention_leaves_recovery_settings_intact():
    args = ["in","-c","32","--species_tree_mode","infer"]
    build = lambda:[sys.executable,"-m","orthohmm",*args]
    cmd = adapt(build,Path("markers.json"))()
    assert cmd[4:]==args
    assert Path(cmd[1]).name=="partial_child.py"
    with pytest.raises(ValueError):
        adapt(lambda:build()+["--species_tree","guide.nwk"],Path("bad.json"))()
