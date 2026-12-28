"""The compact receipts must catch substitution after a restore."""
from hashlib import sha256
import shutil
import subprocess

import pytest

import ablation_archive as a


@pytest.fixture
def example(tmp_path, monkeypatch):
    monkeypatch.setattr(a,"RUNS",("R660",))
    monkeypatch.setattr(a,"STEMS",("hierarchical_orthogroups",))
    run, rel = next(a.paths())
    path = tmp_path/(run+"-qfo")/rel
    path.parent.mkdir(parents=True)
    data = b"query\ttarget\na\tb\n"
    path.write_bytes(data)
    record = dict(source_run=run,path=str(path.relative_to(tmp_path)),bytes=str(len(data)),
                  sha256=sha256(data).hexdigest())
    return path,record


def test_coverage():
    assert len(set(a.paths()))==48


def test_restored(tmp_path, example):
    path, row = example
    assert a.check(tmp_path,[row])==path.stat().st_size
    path.write_bytes(path.read_bytes().replace(b"a",b"z"))
    with pytest.raises(ValueError,match="Original bytes"):
        a.check(tmp_path,[row])


def test_link(tmp_path, example):
    path, row = example
    target = path.rename(tmp_path/"other")
    path.symlink_to(target)
    with pytest.raises(ValueError,match="by value"):
        a.check(tmp_path,[row])


def test_inventory(tmp_path, example):
    _, row = example
    with pytest.raises(ValueError,match="Incomplete"):
        a.check(tmp_path,[])
    with pytest.raises(ValueError,match="Unexpected"):
        a.check(tmp_path,[dict(row,path="outside")])


@pytest.mark.skipif(not shutil.which("zstd"), reason="Optional local archive decoder")
def test_archive(tmp_path, example):
    path, row = example
    out = path.with_suffix(".tsv.zst")
    subprocess.run(["zstd","-q",path,"-o",out],check=True)
    row["archive_bytes"],row["archive_sha256"] = a.fingerprint(out)
    assert a.check(tmp_path,[row],True)==path.stat().st_size
    with pytest.raises(ValueError,match="Original bytes"):
        a.check(tmp_path,[dict(row,sha256="0"*64)],True)
    out.write_bytes(b"truncated")
    with pytest.raises(ValueError,match="Archive bytes"):
        a.check(tmp_path,[row],True)
    with pytest.raises(ValueError,match="Cannot decode"):
        a.decoded(out)
