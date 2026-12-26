import pytest
from common import write
import tree_increment as s


def test_parent_requires_tree_only_change(monkeypatch,tmp_path):
    monkeypatch.setattr(s,"REC",tmp_path)
    files={"phylogeny.py":"1","engine.py":"x"}
    for label,lib,code in [("A","L",files),("B","L",dict(files,**{"phylogeny.py":"2"})),
                          ("C","L",{"phylogeny.py":"2"}),("D","K",files),("E","L",files)]:
        write(tmp_path/(label+".json"),dict(leiden=lib,files=code))
    assert s.select("A","B")==["phylogeny.py"]
    for label in ("A","C","D","E"):
        with pytest.raises(ValueError):
            s.select("A",label)
