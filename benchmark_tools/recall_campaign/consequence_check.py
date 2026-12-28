"""R1001. Read back new links by origin, withholding reason, component and scoring unit."""
import sys

import numpy as np

from common import digest, timed
import consequence_trial as src
import consequence_walks as explicit
import donor_check as read
from endpoint_tables import keyed
from family_exchange import fingerprint
from report import table
from second_opportunities import verified
from validation_register import records
import witness_check as previous


def lower(a,upper):
    for genes,old,_,_ in src.op.graph.blocks(a,upper):
        fixed = old.tolist()
        rows = src.op.graph.adjacency(len(genes),fixed)
        path = src.op.graph.judge(rows,None,None)
        if any(path(x,y) for x,y in fixed):
            raise ValueError("Inconsistent old component")


def membership(options,a):
    on = np.zeros(len(options),bool)
    _,idx,_ = np.intersect1d(options,a,return_indices=True)
    on[idx] = True
    return on


def reproduce(a,d,lca,upper,direct,evidence,path):
    lower(a,upper)
    supports = np.stack([membership(upper,evidence[k]) for k in ("clear","one","quartet")])
    opp = membership(upper,np.setdiff1d(direct,evidence["clear"]))
    step,cause,veto = explicit.replay(a,d.sp,lca,upper,supports,opp)
    structural = (step[0]>=0)&np.isin(veto[0],[0,2])
    ok = (step>=0)&(veto==0)
    data = dict(seeds=upper[supports[0]],closure=upper[step[0]>=0],structural=upper[structural],
                supported=upper[ok[0]],third=upper[ok[1]],dispersed=upper[ok[2]])
    if np.any(ok & opp):
        raise ValueError("Contradicted match admitted")
    expected = dict(**data,step=step,veto=veto,why=cause)
    with np.load(path/"products.npz") as f:
        if set(f.files)!=set(expected) or any(not np.array_equal(f[k],v) for k,v in expected.items()):
            raise ValueError("Propagation differs")
    saved = records("R1000_rounds")
    for row,new in zip(saved,src.op.inventory(step,cause,veto),strict=True):
        if any(row[k]!=str(v) for k,v in new.items()):
            raise ValueError("Propagation history")
    return data,step,veto


def origins(refs,upper,step,veto):
    for s,name in enumerate(("clear","one","quartet")):
        for label,mask in (("unreached",step[s]<0),("seed",step[s]==0),("propagated",step[s]>0)):
            for code in range(1 if label=="unreached" else 4):
                edges = upper[mask & (veto[s]==code)]
                for r in refs:
                    if len(edges):
                        units,seen = read.incidence(r,edges)
                    else:
                        length = len(r.families) if r.name=="SwissTrees" else 1
                        units,seen = [(0,0,0)]*length,0
                    for j,(tp,fp,_) in enumerate(units):
                        yield dict(source=name,origin=label,veto=code,offers=len(edges),endpoint=r.name,unit=j,
                                   assessed=seen,added_tp=tp,added_fp=fp)


def recount(d,a,lca,upper,sets,refs):
    scores = keyed(records("R1000_scores"),"rule","endpoint")
    units = keyed(records("R1000_units"),"rule","endpoint","unit")
    audits = keyed(records("R1000_audit"),"rule")
    if (len(scores),len(units),len(audits))!=(18,120,6):
        raise ValueError("Incomplete products")
    base = src.design(a.groups,a.pairs,d.sp)
    prior = {r.name:read.incidence(r,a.pairs) for r in refs}
    for name,edges in sets.items():
        if len(np.setdiff1d(edges,upper)):
            raise ValueError("Unexpected proposal")
        calls = np.union1d(a.pairs,edges)
        groups = np.unique(read.union(a.groups,edges),return_inverse=True)[1].reshape(-1)
        inside = np.count_nonzero(a.groups[edges//d.n]==a.groups[edges%d.n])
        facts = dict(upper=len(upper),source=fingerprint(upper),added=len(edges),within=inside,
                     between=len(edges)-inside,additions=fingerprint(edges),membership=fingerprint(groups),
                     pair_hash=fingerprint(calls))
        full = dict(**facts,**src.design(groups,calls,d.sp),**{"old_"+k:v for k,v in base.items()})
        if len(calls)!=len(a.pairs)+len(edges) or any(audits[name,][k]!=str(v) for k,v in full.items()):
            raise ValueError("Different scientific product")
        topo = {} if name in ("seeds","closure") else read.topology(d.sp,calls,edges,lca,True)
        for r in refs:
            extra = previous.score(r,name,calls,scores[name,r.name],units,prior[r.name])
            yield dict(rule=name,**facts,**extra,**topo)


def run(label):
    dest = src.budget(label,"R1001")
    clock = {}
    with timed(clock,"read"):
        d,a,lca,upper,direct,evidence,original = src.sources()
        root,receipt,proof = verified("R1000",d.name)
        if (receipt["lock"]!=src.op.LOCK or receipt["sources"]!=original or
                receipt["code"]!=digest(src.__file__) or receipt["algorithm"]!=digest(src.op.__file__)):
            raise ValueError("Different source")
    with timed(clock,"replay"):
        data,step,veto = reproduce(a,d,lca,upper,direct,evidence,root)
    with timed(clock,"check"):
        view = src.scorer.response.dataset(d.name)
        if d.ids!=view.ids or not np.array_equal(d.sp,view.sp):
            raise ValueError("Different order")
        table(dest/"checks.tsv",list(recount(d,a,lca,upper,data,view.refs)))
        table(dest/"origins.tsv",list(origins(view.refs,upper,step,veto)))
    src.finish(dest,code=digest(__file__),checker=digest(explicit.__file__),clock=clock,R1000=proof)


if __name__=="__main__":
    run(sys.argv[1])
