from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest

import repeat_cost as cost
import repeat_summary as summary
from orthohmm.recovery_evidence import leaders
from overlap_probe import identify


def mock_run():
    sp = np.array([0,1,1],np.int32)
    h = tuple(np.asarray(x) for x in ([0,0],[1,2],[2.,1.]))
    ref = {"digests":identify(leaders(sp,h,h)),"ranked":1}
    fn = SimpleNamespace(leaders=leaders,_compact=lambda sp:True)
    return list(cost.costs(dict(old=fn,new=fn),"ob4",sp,h,h,ref))


def test_cost_checks():
    rows = mock_run()
    assert len(summary.pairs(rows))==10
    for field,val in (("position",2),("cpu_s",-1),("wall_s","NaN"),("cumulative_process_kib",0),
                      ("inputs","wrong"),("ranks","wrong")):
        altered = deepcopy(rows)
        altered[0][field] = val
        with pytest.raises(ValueError):
            summary.pairs(altered)
    for altered in (rows[:-1],rows+[rows[3]]):
        with pytest.raises(ValueError):
            summary.pairs(altered)


def test_pair_order_and_excluding_warmup(monkeypatch):
    rows = mock_run()
    monkeypatch.setattr(summary,"records",lambda *a,**kw: [dict(genes=3,cpu_s=10000,wall_s=500)])
    for row in rows:
        row["cpu_s"] = (10000 if row["block"]==0 else
                        (1.25 if row["implementation"]=="new" else 1.))
    w,c = list(summary.measurements(rows,"qfo"))
    assert w["metric"]=="wall_s" and not w["investigate"]
    assert c["ratio"]==1.25 and c["paired_change"]==.25 and c["investigate"]==1


def test_required_decisions():
    rows = []
    for n in (3,130):
        for arm in ("old","new"):
            for x,y in summary.EXAMPLES:
                stop = x!=y and (arm=="new" or x>2. or (n==3 and y>2.))
                rows.append(dict(genes=n,implementation=arm,before=x,after=y,
                             outcome="stopped" if stop else "ranked"))
    assert sum(summary.examples(rows).values())==17
    with pytest.raises(ValueError):
        summary.examples(rows[:-1])
    rows[-1]["outcome"]="ranked"
    with pytest.raises(ValueError):
        summary.examples(rows)
