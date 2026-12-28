import numpy as np
import pytest

import unavoidable_check as reader
import unavoidable_effects as p


def examples():
    slots = np.arange(4)
    data = dict(envelope=slots[1:],symmetric=slots[[1,3]],tiered=slots[2:])
    old = slots[1:3]
    rows = []
    for part,ids in reader.joint(slots,old,data):
        for unit in ("0","1"):
            rows.append(dict(endpoint="SwissTrees",unit=unit,**part,offers=len(ids),
                             scored_keys=1,added_tp=int(ids[0]!=1),added_fp=int(ids[0]==1)))
    tally = {}
    targets,overlap = {},{}
    for name,ids in dict(**data,vacant=old,slots=slots).items():
        targets[name,] = dict(added=len(ids))
        overlap[name,] = dict(joint=len(np.intersect1d(old,ids)))
        tally[name] = dict(old_tp=25,old_fp=3,tp=25+len(ids)-(1 in ids),fp=3+(1 in ids))
    return rows,{("SwissTrees",i):tally for i in ("0","1")},targets,overlap


def test_joint_keeps_repeated_units():
    detail = p.compare(*examples())
    hit, = [r for r in detail if (r["endpoint"],r["rule"],r["outcome"])==("SwissTrees","tiered","tp")]
    assert hit["slots"]==6 and hit["forced"]==2 and hit["joint"]==2 and hit["rescued"]==2
    error, = [r for r in detail if (r["endpoint"],r["rule"],r["outcome"])==("SwissTrees","tiered","fp")]
    assert error["lost"]==2 and error["retained"]==0


@pytest.mark.parametrize("case",["incomplete","duplicate","bound","total","pattern","movement"])
def test_must_reconcile(case):
    rows,counts,targets,overlap = examples()
    if case=="incomplete":
        rows.pop()
    elif case=="duplicate":
        rows.append(rows[0])
    elif case=="bound":
        rows[0]["tiered"] = 1
    elif case=="total":
        targets["envelope",]["added"] += 1
    elif case=="pattern":
        overlap["tiered",]["joint"] = 4
    else:
        rows[0]["added_tp"] = 0
    with pytest.raises(ValueError):
        p.compare(rows,counts,targets,overlap)


def history():
    base = dict(old_calls=100,old_groups=20,offers="abc",tiers="def",slots=5,within=0)
    control = {("vacant",):dict(added=2),("slots",):dict(base,added=5,additions="abc")}
    audit,overlap,rows = {},{},[]
    for k,n in zip(p.ORDER,(4,2,3),strict=True):
        audit[k,] = dict(base,added=n,between=n,calls=100+n)
        overlap[k,] = dict(before=2,joint=2,after=n,only_before=0,only_after=n-2)
        for i,t in enumerate(((5 if k=="envelope" else 4)-n,0),1):
            rows.append(dict(rule=k,path=t,triple=0,both=0,weak=t,clear=0,one=0,quartet=0,step=i,remaining=n))
    return audit,control,overlap,rows


def test_upper_bound_is_not_a_prediction():
    audit,control,overlap,rows = history()
    assert p.histories(audit,control,overlap,rows)==dict(envelope=0,symmetric=2,tiered=2)
    overlap["envelope",].update(joint=1,only_before=1,only_after=3)
    with pytest.raises(ValueError,match="outside"):
        p.histories(audit,control,overlap,rows)
    with pytest.raises(ValueError,match="Upper bound"):
        list(reader.joint(np.arange(3),np.array([0]),dict.fromkeys(p.ORDER,np.array([1,2]))))
