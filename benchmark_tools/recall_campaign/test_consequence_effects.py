import pytest

import consequence_effects as c


def test_availability():
    pick = lambda *args:list(c.selected(*args))
    assert pick("one","seed",0)==["tiered","third"]
    assert pick("clear","seed",2)==["tiered","seeds","closure","structural"]
    assert pick("clear","propagated",0)==["tiered","closure","structural","supported"]
    assert pick("clear","unreached",0)==["tiered"]
    assert pick("quartet","propagated",1)==["tiered"]


def test_steps_and_reasons():
    rows = []
    sizes = {}
    for source in c.SOURCES:
        for j,n in enumerate((33,10,2)):
            rows.append(dict(source=source,step=j,kept=n-2,paths=0,opposed=1,both=1,chosen=n,
                             **{"cause_"+str(k):(n if k==j else 0) for k in range(8)}))
        for k in range(4):
            sizes[source,"seed",k] = [31,0,1,1][k]
            sizes[source,"propagated",k] = [8,0,2,2][k]
    result = c.history(rows[::-1],sizes)
    assert result["structural"]==result["third"]==3
    assert result["closure"]==result["seeds"]==0
    rows[0]["cause_0"] = 22
    with pytest.raises(ValueError):
        c.history(rows,sizes)


def cells():
    data,counts = [],{}
    for i in range(20):
        u = str(i)
        for source in c.SOURCES:
            for k,v in c.PARTS:
                seed = int(k=="seed" and v==0)
                data.append(dict(source=source,origin=k,veto=str(v),endpoint="E",unit=u,offers=seed,
                                 added_tp=seed,added_fp=0,assessed=seed))
        for rule in ("tiered",*c.ORDER):
            counts[rule,"E",u] = dict(old_tp=9,old_fp=10,old_fn=3,tp=10,fp=10,fn=2)
    return data,counts


def test_reconciliation():
    data,counts = cells()
    sizes,coverage = c.totals(data,counts)
    assert sizes["one","seed",0]==coverage["one","seed",0,"E"]==1


@pytest.mark.parametrize("defect",["invented","exposure","grid","reference"])
def test_inconsistency(defect):
    data,counts = cells()
    if defect=="invented":
        counts["seeds","E","1"]["tp"] += 1
    elif defect=="grid":
        data.pop()
    elif defect=="reference":
        counts["closure","E","1"]["old_fp"] += 1
    else:
        data[0]["assessed"] = 2
    with pytest.raises(ValueError):
        c.totals(data,counts)
