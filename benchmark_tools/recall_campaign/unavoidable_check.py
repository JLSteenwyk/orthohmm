"""R996. Rebuild ordered decisions, final products, and intersecting exposures."""
import sys

import numpy as np

from common import digest, timed
import donor_check as read
from endpoint_tables import keyed
from family_exchange import fingerprint
from report import table
from second_opportunities import verified
import unavoidable_decode as explicit
import unavoidable_trial as src
from validation_register import records
import witness_check as previous


def joint(slots,prior,data):
    mask = np.zeros(len(slots),np.int8)
    for j,part in enumerate((prior,data["envelope"],data["symmetric"],data["tiered"])):
        idx = np.isin(slots,part)
        if not np.array_equal(slots[idx],part):
            raise ValueError("Outside the slot set")
        mask[idx] += (1<<j)
    if np.any((mask!=0)&((mask&2)==0)):
        raise ValueError("Upper bound")
    for code in np.unique(mask):
        yield dict(zip(("vacant","envelope","symmetric","tiered"),
                       [(int(code)>>i)&1 for i in range(4)],strict=True)),slots[mask==code]


def recount(d,a,lca,slots,old,sets,tiers):
    audits = keyed(records("R995_audit"),"rule")
    units = keyed(records("R995_units"),"rule","endpoint","unit")
    scores = keyed(records("R995_scores"),"rule","endpoint")
    if (len(audits),len(scores),len(units))!=(3,9,60):
        raise ValueError("Score grid")
    base = src.src.design(a.groups,a.pairs,d.sp)
    view = src.src.src.response.dataset(d.name)
    if not np.array_equal(d.sp,view.sp) or d.ids!=view.ids:
        raise ValueError("Wrong input")
    original = {r.name:read.incidence(r,a.pairs) for r in view.refs}
    checks,overlap,cells = [],[],[]
    for name,added in sets.items():
        calls = np.union1d(a.pairs,added)
        inside = np.count_nonzero(a.groups[added//d.n]==a.groups[added%d.n])
        groups = np.unique(read.union(a.groups,added),return_inverse=True)[1].reshape(-1)
        facts = dict(slots=len(slots),offers=fingerprint(slots),tiers=fingerprint(tiers),within=inside,
                     between=len(added)-inside,added=len(added),additions=fingerprint(added),
                     membership=fingerprint(groups),pair_hash=fingerprint(calls))
        expected = dict(**facts,**src.src.design(groups,calls,d.sp),**{"old_"+k:v for k,v in base.items()})
        if (len(calls)!=len(a.pairs)+len(added)
                or any(str(v)!=audits[name,][k] for k,v in expected.items())):
            raise ValueError("Product audit")
        topology = {} if name=="envelope" else read.topology(d.sp,calls,added,lca,True)
        for r in view.refs:
            extra = previous.score(r,name,calls,scores[name,r.name],units,original[r.name])
            checks.append(dict(rule=name,**facts,**topology,**extra))
        overlap.append(dict(rule=name,**previous.compare(old,added)))
    for which,keys in joint(slots,old,sets):
        for r in view.refs:
            detail,pairs = read.incidence(r,keys)
            for j,(tp,fp,_) in enumerate(detail):
                cells.append(dict(endpoint=r.name,unit=j,**which,offers=len(keys),
                                  scored_keys=pairs,added_tp=tp,added_fp=fp))
    return checks,overlap,cells


def run(label):
    dest = src.budget(label,"R996")
    clock = {}
    with timed(clock,"read"):
        d,a,lca,slots,old,evidence,source = src.inputs()
        path,ticket,receipt = verified("R995",d.name)
        if (ticket["code"]!=digest(src.__file__) or ticket["operator"]!=digest(src.op.__file__)
                or ticket["graph"]!=digest(src.op.graph.__file__) or ticket["sources"]!=source
                or ticket["lock"]!=src.op.LOCK):
            raise ValueError("Unmatched sources")
        support = np.zeros(len(slots),np.int8)
        for rank,key in enumerate(("clear","one","quartet")):
            hits = np.isin(slots,evidence[key])
            if not np.array_equal(slots[hits],evidence[key]) or np.any(support[hits]!=rank):
                raise ValueError("Wrong support")
            support[hits] += 1
    with timed(clock,"explicit"):
        steps,causes = explicit.replay(a,d.sp,lca,slots,support)
        data = {k:slots[steps[i]==0] for i,k in enumerate(("envelope","symmetric","tiered"))}
        compare = dict(**data,steps=steps,causes=causes,tiers=support)
        with np.load(path/"offers.npz") as f:
            if set(f.files)!=set(compare) or any(not np.array_equal(f[k],v) for k,v in compare.items()):
                raise ValueError("Independent walks disagree")
        rows = records("R995_rounds")
        expected = src.op.history(steps,causes,support)
        if len(rows)!=len(expected) or any(str(v)!=row[k] for row,part in
                zip(rows,expected,strict=True) for k,v in part.items()):
            raise ValueError("Per-round counts")
    with timed(clock,"products"):
        results = recount(d,a,lca,slots,old,data,support)
        for item,rows in zip(("checks","overlap","cells"),results,strict=True):
            table(dest/(item+".tsv"),rows)
    src.finish(dest,dict(code=digest(__file__),walks=digest(explicit.__file__),clock=clock,R995=receipt))


if __name__=="__main__":
    run(sys.argv[1])
