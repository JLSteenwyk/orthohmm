from collections import Counter
from pathlib import Path
import shutil
import subprocess

import pytest

import ablation_archive as earlier
import feature_archive as a


def test_scope():
    keys = [Path(run+"-"+dataset)/file for run,dataset,file in a.paths()]
    prior = {Path(run+"-qfo")/file for run,file in earlier.paths()}
    assert len(set(keys))==len(keys)==77
    assert set(keys).isdisjoint(prior)
    assert Counter(p.suffix for p in keys)=={".tsv":57, ".npz":14, ".npy":6}


@pytest.fixture
def fixture(tmp_path, monkeypatch):
    run,dataset,name = "R227b","qfo","emission.npy"
    monkeypatch.setattr(a,"paths",lambda: [(run,dataset,name)])
    key = Path(run+"-"+dataset)/name
    path = tmp_path/key
    path.parent.mkdir()
    path.write_bytes(b"arbitrary\x00bytes")
    return path,dict(path=str(key),source_run=run,**a.measure(tmp_path,key))


def test_inventory(tmp_path, fixture):
    path,row = fixture
    assert a.check(tmp_path,[row],False)==path.stat().st_size
    with pytest.raises(ValueError,match="Incomplete"):
        a.check(tmp_path,[],False)
    with pytest.raises(ValueError,match="Different inventory"):
        a.check(tmp_path,[dict(row,path="bad")],False)
    with pytest.raises(ValueError,match="Different bytes"):
        a.check(tmp_path,[dict(row,bytes=11)],False)
    dest = path.rename(tmp_path/"other")
    path.symlink_to(dest)
    with pytest.raises(ValueError,match="not links"):
        a.check(tmp_path,[row],False)


@pytest.mark.skipif(not shutil.which("zstd"), reason="Optional local archive decoder")
def test_compressed(tmp_path, fixture):
    path,row = fixture
    out = path.with_suffix(path.suffix+".zst")
    subprocess.run(["zstd","-q",path,"-o",out],check=True)
    row["archive_bytes"],row["archive_sha256"] = a.fingerprint(out)
    assert a.check(tmp_path,[row],True)==path.stat().st_size
    for field in ("archive_bytes","archive_sha256","bytes","sha256"):
        with pytest.raises(ValueError,match="Different bytes"):
            a.check(tmp_path,[{**row,field:"altered"}],True)
