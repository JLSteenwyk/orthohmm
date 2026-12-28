"""R1010: changes to audit inputs are not timing or scientific observations."""
import hashlib
import json
from pathlib import Path

import pytest

import direct_review as review


def create_ticket(folder,r,free=201,drop=None,**changes):
    files = {}
    for filename in review.required(r)-{drop}:
        path = folder/filename
        path.write_text(filename)
        files[filename] = review.digest(path)
    data = dict(**r,job="1",plan=review.STAMP,files=files,free=free*2**30)
    data.update(changes)
    (folder/"direct.json").write_text(json.dumps(data))
    return data


def test_require_method_files_and_bytes(tmp_path):
    first,second,*_ = review.d.design()
    assert review.required(first)-review.required(second)=={"verified.json","metrics.json"}
    data = create_ticket(tmp_path,first,free=200)
    assert review.ticket(tmp_path,first)==(data,review.digest(tmp_path/"direct.json"))
    (tmp_path/"out").mkdir()
    review.ticket(tmp_path,first)
    (tmp_path/"native.log").write_text("changed")
    with pytest.raises(ValueError):
        review.ticket(tmp_path,first)
    create_ticket(tmp_path,first)
    (tmp_path/"extra").touch()
    with pytest.raises(ValueError):
        review.ticket(tmp_path,first)


@pytest.mark.parametrize("extra",({"drop":"metrics.json"},{"drop":"samples.jsonl"},{"free":199},
                                  {"position":2},{"plan":"old"},{"genes":1},{"block":"C"}))
def test_invalid_receipt(tmp_path,extra):
    r = next(review.d.design())
    create_ticket(tmp_path,r,**extra)
    with pytest.raises(ValueError):
        review.ticket(tmp_path,r)


def test_later_free_floor(tmp_path):
    r = list(review.d.design())[1]
    create_ticket(tmp_path,r,free=190)
    review.ticket(tmp_path,r)
    create_ticket(tmp_path,r,free=189)
    with pytest.raises(ValueError):
        review.ticket(tmp_path,r)


def test_source_names_and_order(tmp_path):
    with pytest.raises(ValueError):
        review.group_hash(tmp_path,"*.raw.nwk")
    for name in ("z.raw.nwk","a.raw.nwk","unrelated.nwk"):
        (tmp_path/name).write_text("tree")
    filehash = hashlib.sha256(b"tree").digest()
    expected = hashlib.sha256(b"a.raw.nwk\0"+filehash+b"z.raw.nwk\0"+filehash).hexdigest()
    assert review.group_hash(tmp_path,"*.raw.nwk")==expected
    (tmp_path/"z.raw.nwk").rename(tmp_path/"b.raw.nwk")
    assert review.group_hash(tmp_path,"*.raw.nwk")!=expected


def test_same_settings_except_run_name():
    def example(name,threads="1"):
        return review.normalize(Path(name),dict(
            command=["tool","-out",name+"/out"],environment=dict(TMPDIR=name+"/tmp",OMP_NUM_THREADS=threads),
            tools={"tool":"sha"},host="bizon",code={"source":"sha"}))
    assert example("/one")==example("/two")
    assert example("/one")!=example("/two","2")


def test_dependent_window_and_receipts():
    data = dict(method="m",job="123",settings="same",launch=100.,wall_s=50.,samples_sha256="s")
    metadata = dict(job="123",files={"samples.jsonl":"s"})
    history = {}
    assert review.verified_after(0.,history,data,metadata)==150.
    for k,v in (("launch",149),("job","124"),("settings","other"),("launch",float("nan")),
                ("samples_sha256","bad"),("wall_s",0),("wall_s",float("inf"))):
        with pytest.raises(ValueError):
            review.verified_after(150.,history,{**data,"launch":150.,k:v},metadata)
    assert review.verified_after(150.,history,{**data,"method":"other","launch":151.},metadata)==201.
    assert len(history)==2
