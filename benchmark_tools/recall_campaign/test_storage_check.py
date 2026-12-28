from hashlib import sha256
import json
from pathlib import Path
from shutil import copytree

import pytest

import storage_check as c


def test_only_diagnostic_copies():
    pairs = c.pairs()
    assert len(pairs)==99 and len(set(pairs.values()))<99
    for src,ref in pairs.items():
        assert not src.is_absolute() and not ref.is_absolute()
        assert src.name==ref.name and ".." not in src.parts and ".." not in ref.parts
        assert src.parts[1]=="results" or src.parts[2].startswith("failed_")
        assert "R836" not in str(src) and "R1009" not in str(src)
        assert ref not in pairs


def test_extra_copy_required_at_origin(tmp_path):
    refs = {Path("copy"):Path("reference")}
    a,b = tmp_path/"copy",tmp_path/"reference"
    b.write_bytes(b"1")
    a.symlink_to(b)
    with pytest.raises(ValueError,match="independent"):
        c.copies(tmp_path,refs,True)
    with pytest.raises(ValueError,match="Restore"):
        c.copies(tmp_path,refs,False)
    two = tmp_path/"independent"
    two.write_bytes(b"2")
    a.unlink()
    a.symlink_to(two)
    with pytest.raises(ValueError,match="Different"):
        c.copies(tmp_path,refs,True)
    two.write_bytes(b"1")
    expect = c.copies(tmp_path,refs,True)
    a.unlink()
    a.write_bytes(b"1")
    assert c.copies(tmp_path,refs,False)==expect
    p, = expect
    assert p["bytes"]==1 and p["sha256"]==sha256(b"1").hexdigest()


def test_tree_hash_covers_unlisted_files_and_names(tmp_path):
    src = tmp_path/"src"
    dest = tmp_path/"export"
    data = tmp_path/"data"
    data.mkdir()
    link = src/c.TREE
    link.parent.mkdir(parents=True)
    link.symlink_to(data,target_is_directory=True)
    v = data/"verified.json"
    (data/"primary").write_bytes(b"z")
    v.write_text(json.dumps({"files":{"primary":sha256(b"z").hexdigest()}}))
    h = c.fingerprint(v)[1]
    expected, = c.tree(src,h,True)
    assert expected["tracked"]==1 and expected["files"]==2
    (data/"nested").symlink_to(v)
    with pytest.raises(ValueError,match="Nested link"):
        c.tree(src,h,True)
    (data/"nested").unlink()
    extra = data/"extra"
    extra.write_bytes(b"z")
    more, = c.tree(src,h,True)
    assert more["files"]==3 and more["sha256"]!=expected["sha256"]
    extra.rename(data/"renamed")
    moved, = c.tree(src,h,True)
    assert more["sha256"]!=moved["sha256"] and more["bytes"]==moved["bytes"]
    copytree(src,dest)
    assert c.tree(dest,h,False)==[moved]
    with pytest.raises(ValueError,match="Unexpected storage"):
        c.tree(src,h,False)
    (data/"primary").write_bytes(b"changed")
    with pytest.raises(ValueError,match="product changed"):
        c.tree(src,h,True)
    (data/"primary").unlink()
    with pytest.raises(ValueError,match="incomplete"):
        c.tree(src,h,True)
