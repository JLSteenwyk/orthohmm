import hashlib
import numpy as np
import pytest

from accuracy_cli import validate_receipt
from common import digest,write
from official_recall import agreement,closure,submit


def test_reject_non_frozen_builds_and_changed_inputs(tmp_path):
    p=tmp_path/"freeze.json"
    write(p,dict(status="frozen",dirty=False))
    assert validate_receipt(p,digest(p))["status"]=="frozen"
    with pytest.raises(ValueError,match="checksum"):
        validate_receipt(p,"changed")
    for i,(status,dirty) in enumerate((("validation",False),("frozen",True))):
        p=tmp_path/f"trial{i}.json"
        write(p,dict(status=status,dirty=dirty))
        with pytest.raises(ValueError,match="clean"):
            validate_receipt(p,digest(p))


def test_submission_membership_is_not_the_phylogenetic_pair_set(tmp_path):
    g=np.array([3,3,3,4])
    sp=np.array([0,1,0,2])
    names=["sp|Z|a","sp|C|b","sp|A|a","sp|D|c"]
    keys=closure(g,sp,2)
    assert keys.tolist()==[1,6]
    path=tmp_path/"seq.tsv"
    assert submit(path,names,sp,g,keys)==hashlib.sha256(keys).hexdigest()
    assert path.read_text()=="C\tZ\nA\tC\n"
    path=tmp_path/"phy.tsv"
    submit(path,names,sp,g,keys[:1])
    assert path.read_text()=="C\tZ\n"
    for count in (1,3):
        with pytest.raises(ValueError,match="pair"):
            closure(g,sp,count)
    with pytest.raises(ValueError,match="ambiguity"):
        submit(tmp_path/"dup",["sp|A|a",*names[1:]],sp,g,keys)
    for i,invalid in enumerate(([2],[3],[6,1],[1,1],[4],[0],[16],[-1],[])):
        with pytest.raises(ValueError):
            submit(tmp_path/f"invalid{i}",names,sp,g,np.array(invalid,np.int64))


def test_compare_each_native_axis():
    expected={"VGNC":dict(precision=.8,recall=.8,f1=.8)}
    agreement({"VGNC F":expected["VGNC"]},expected)
    with pytest.raises(ValueError,match="Endpoint"):
        agreement({},expected)
    changed={"VGNC F":dict(precision=.9,recall=.8,f1=.8)}
    with pytest.raises(ValueError,match="precision"):
        agreement(changed,expected)
