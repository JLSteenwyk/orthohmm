"""R953. Offered packets first; labels and attribution only after selections are fixed."""
from collections import defaultdict
import os
import shutil
import sys

import numpy as np

import bridge_read
from common import HERE, REC, digest, task_cpus, timed, write
from donor_check import incidence, topology, rates, union
import donor_trial
from exchange_qfo import design
from family_exchange import fingerprint
from report import table
from second_opportunities import verified
from scores import Outcome
import witness_check
import witness_components as op


def read():
    d,a,b,lca,proof = donor_trial.origin()
    slots,added,stamp = witness_check.offerings(d,a,b,proof)
    path,source,earlier = verified("R949",d.name)
    _,check,second = verified("R950",d.name)
    if (source["lock"]!=witness_check.src.op.LOCK or check["R949"]!=earlier or
            check["R939"]!=stamp or check["code"]!=digest(witness_check.__file__)
            or any(source["receipts"][k]!=v for k,v in proof.items())):
        raise ValueError("Unverified intermediate")
    with np.load(path/"offers.npz") as f:
        prior = {k:f[k] for k in op.SOURCES}
    for keys in [added,*prior.values()]:
        if not np.array_equal(np.intersect1d(keys,slots),keys):
            raise ValueError("Proposal outside verified slots")
    proof.update(R939=stamp,R949=earlier,R950=second)
    return d,a,lca,added,prior,proof


def assign(ref,added,idx):
    """Separate scoring incidences, including shared tree keys, from unique keys."""
    scored = Outcome(ref,pairs=added)
    def bucket(keys,units):
        pos = np.searchsorted(added,keys)
        if not np.array_equal(added[pos],keys):
            raise ValueError("Unassigned key")
        pos = pos.astype(np.int64)
        return pos,idx[pos],units

    if ref.name=="VGNC":
        keys = np.array([x*ref.n+y for x,y in scored.fp],np.int64)
        positive = bucket(ref.keys[scored.tp],np.zeros(scored.tp.sum(),np.int64))
        negative = bucket(keys,np.zeros(len(keys),np.int64))
    else:
        neg = np.asarray(sorted(scored.fp),np.int64)
        positive = bucket(ref.keys[scored.tp],ref.fi[scored.tp])
        negative = bucket(ref.keys[neg],ref.fi[neg])
    individual = np.union1d(positive[0],negative[0])
    # Unit contributions can exceed unique coverage. Keep long format sparse.
    count = defaultdict(lambda:[0,0])
    for index,(_,packets,units) in enumerate((positive,negative)):
        for group,i in zip(packets,units,strict=True):
            count[int(group),int(i)][index] += 1
    if (len(positive[0])!=scored.summary["tp"] or len(negative[0])!=scored.summary["fp"]
            or np.intersect1d(positive[0],negative[0]).size):
        raise ValueError("Wrong signed incidences")
    return count,individual


def outcome_tables(refs,added,idx,bits,owner):
    cells = []
    seen = {}
    for ref in refs:
        counts,scored = assign(ref,added,idx)
        seen[ref.name] = scored
        for (i,unit),(t,f) in sorted(counts.items()):
            cells.append(dict(endpoint=ref.name,unit=unit,component=i,owner=owner[i],mask=bits[i],
                              tp=t,fp=f))
    levels = np.unique(bits)
    summary = []
    all_scored = np.unique(np.concatenate(list(seen.values())))
    for mask in levels:
        members = bits[idx]==mask
        total = int(members.sum())
        common = dict(mask=mask,components=int((bits==mask).sum()),additions=total,
                      assessed=int(members[all_scored].sum()))
        for name,pos in seen.items():
            known = int(members[pos].sum())
            summary.append(dict(**common,endpoint=name,scored=known,unassessed=total-known))
    return cells,summary


def run(label):
    if (label!="R953-qfo" or task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30 or
            digest(HERE/"COMPONENT_WITNESSES.md")!=op.LOCK):
        raise ValueError("Allocation or lock")
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock,"sources"):
        bridge_read.validate_build()
        d,a,lca,added,prior,proof = read()
        old = design(a.groups,a.pairs,d.sp)
    with timed(clock,"screen"):
        idx,owner,bits,hits = op.screen(a,added,prior)
        np.savez_compressed(dest/"support.npz",index=idx,coarser=owner,mask=bits,counts=hits,edges=added)
        offers = list(op.products(added,idx,bits))
        if tuple(r for r,_,_ in offers)!=op.RULES:
            raise ValueError("Wrong offer grid")
        audit = []
        for r,take,keys in offers:
            state = donor_trial.op.combine(a,keys,d.sp)
            final = design(state.groups,state.pairs,d.sp)
            if (old["calls"]+len(keys)!=final["calls"] or old["groups"]<final["groups"]
                    or not np.array_equal(state.groups,op.partition(a.groups,keys))):
                raise ValueError("Wrong membership")
            cond = r.split("_")[1]
            direct = np.intersect1d(keys,prior[cond])
            if hits[take,op.SOURCES.index(cond)].sum()!=len(direct):
                raise ValueError("Wrong direct accounting")
            topo = topology(d.sp,state.pairs,keys,lca,True)
            if topo["components"]!=take.sum():
                raise ValueError("Not intact components")
            audit.append(dict(rule=r,available=len(added),packets=len(bits),packet_hash=fingerprint(idx),
                              before=fingerprint(added),selection=fingerprint(take),added=len(keys),
                              direct=len(direct),direct_hash=fingerprint(direct),additions=fingerprint(keys),
                              membership=fingerprint(state.groups),pair_hash=fingerprint(state.pairs),
                              **topo,**final,**{"old_"+k:v for k,v in old.items()}))
        table(dest/"audit.tsv",audit)
    with timed(clock,"score"):
        view = bridge_read.response.dataset(d.name)
        if view.ids!=d.ids or not np.array_equal(view.sp,d.sp):
            raise ValueError("Inputs do not match")
        scores,units,checks = [],[],[]
        for (rule,take,keys),row in zip(offers,audit,strict=True):
            state = donor_trial.op.combine(a,keys,d.sp)
            computed = np.union1d(a.pairs,keys)
            grouping = op.numbered(union(a.groups,keys[::-1]))
            if (row["pair_hash"]!=fingerprint(state.pairs) or not np.array_equal(computed,state.pairs)
                    or not np.array_equal(grouping,state.groups)):
                raise ValueError("Wrong outcome")
            for ref in view.refs:
                measured,detail = bridge_read.assess(ref,a,state,len(keys))
                count,examined = incidence(ref,computed)
                _,older = incidence(ref,a.pairs)
                counts = [tuple(k[w] for w in ("tp","fp","fn")) for k in detail]
                if (count!=counts or len(state.pairs)-examined!=measured["unscored"]
                        or rates(ref.name,count)!=tuple(measured[w] for w in ("precision","recall","f1"))):
                    raise ValueError("Different scoring")
                p,r,f = rates(ref.name,count)
                checks.append(dict(rule=rule,endpoint=ref.name,precision=p,recall=r,f1=f,
                                   scored=examined-older,added=len(computed)-len(a.pairs),
                                   membership=fingerprint(grouping),pair_hash=fingerprint(computed),
                                   additions=fingerprint(np.setdiff1d(computed,a.pairs,assume_unique=True)),
                                   checked=row["checked"],incidences=row["incidences"],
                                   incompatible=row["incompatible"],components=int(take.sum())))
                scores.append(dict(rule=rule,endpoint=ref.name,**measured))
                units.extend(dict(rule=rule,endpoint=ref.name,**k) for k in detail)
        cells,summary = outcome_tables(view.refs,added,idx,bits,owner)
        for tag,rows in zip(("scores","units","labels","summary","checks"),
                            (scores,units,cells,summary,checks),strict=True):
            table(dest/(tag+".tsv"),rows)
    if sum(p.stat().st_size for p in dest.iterdir())>384*2**20:
        raise ValueError("Storage limit")
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],code=digest(__file__),
          algorithm=digest(op.__file__),lock=op.LOCK,clock=clock,sources=proof,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
