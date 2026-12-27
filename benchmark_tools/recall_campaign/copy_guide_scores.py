"""R824. Local QfO readback of complete home and reciprocal supplied-guide runs."""
import os
import sys

import numpy as np

import copy_calls as native
import copy_guides as supplied
from copy_guide_effects import STRATA, CELLS, MOVES
from common import REC, PHY, digest, read, task_cpus, timed, verify, write
from panel import rows
from reference import contains
from report import table
from scores import Outcome
from validation_register import records, check


def matched(d, policy):
    job = supplied.SOURCES[policy]
    folder,path,_,groups,_,pairs,receipt = native.readback(d,job,job)
    meta, = records("R800_audit",policy=policy)
    if (receipt!=meta["sha"] or digest(path)!=meta["input_sha"] or meta["job_id"]!=job
            or digest(folder/PHY/native.guide.GUIDE)!=meta["guide"]
            or digest(folder/PHY/native.study.phy.FILES[1])!=meta["pairs_sha"]
            or len(pairs)!=int(meta["delivered_pairs"])):
        raise ValueError("Native endpoint differs")
    return meta,groups,pairs


def exchange(d, home, other):
    meta,membership,pairs = home
    src = other[0]
    if meta["guide"]==src["guide"]:
        return pairs,meta["sha"],meta["pairs_sha"],True
    key, = (k for k,v in supplied.REPLAYS.items() if v==(meta["policy"],src["policy"]))
    root = supplied.demand.checked(key)
    proof = read(root/"verified.json")
    row, = rows(root/"guides.tsv")
    expected, = records("R818_plan",experiment=key)
    if (any(row[k]!=v for k,v in expected.items()) or proof["protocol"]!=supplied.LOCK
            or row["home"]!=meta["sha"] or row["other"]!=src["sha"]
            or row["home_guide"]!=meta["guide"] or row["donor_guide"]!=src["guide"]
            or row["home_nested"]!=meta["donor_nested"] or row["donor_nested"]!=src["donor_nested"]):
        raise ValueError("Wrong paired guide or family source")
    post,data,receipt = native.study.read_phy(d,key,meta["policy"],supplied.__file__)
    a,b = np.divmod(data,d.n)
    if (len(data)!=int(row["ortholog_pairs"]) or np.any(post[a]!=post[b])
            or np.any(membership[a]!=membership[b])):
        raise ValueError("Unexpected delivered pairs")
    return data,receipt,digest(root/"out"/PHY/native.study.phy.FILES[1]),False


def coverage(d,r,z,total):
    plus = set(map(int,r.keys[z.tp]))
    minus = {a*d.n+b for a,b in z.fp} if r.name=="VGNC" else {int(r.keys[k]) for k in z.fp}
    if plus & minus or total<len(plus)+len(minus):
        raise ValueError("Contradictory reference counts")
    return dict(positive_keys=len(plus),negative_keys=len(minus),unlabelled=total-len(plus)-len(minus))


def moves(a,b):
    same = int(contains(a,b).sum())
    return dict(common=same,new=len(b)-same,removed=len(a)-same)


def panel(d, medium):
    home = dict(zip("AB",(matched(d,p) for p in STRATA[medium]),strict=True))
    audit,cells = [],{}
    for key in CELLS:
        a,b = key
        left,right = home[a],home[b]
        meta = left[0]
        if a==b:
            data,proof,h,same = left[-1],meta["sha"],meta["pairs_sha"],True
        else:
            data,proof,h,same = exchange(d,left,right)
        cells[key] = data
        audit.append(dict(medium=medium,cell=key,policy=meta["policy"],guide_source=right[0]["policy"],
                          guide=right[0]["guide"],input_sha=meta["input_sha"],trees=meta["trees"],
                          pairs=len(data),receipt=proof,pairs_sha=h,identity=same))
    raw = {k:moves(cells[a],cells[b]) for k,(a,b) in MOVES.items()}
    scores,units,changes = [],[],[]
    for ref in d.refs:
        results = {k:Outcome(ref,pairs=v) for k,v in cells.items()}
        for k,z in results.items():
            if k[0]==k[1]:
                old, = records("R800_scores",policy=home[k[0]][0]["policy"],endpoint=ref.name,layer="delivered")
                for field in native.PANEL:
                    check(z.summary[field],old[field],field)
            scores.append(dict(medium=medium,cell=k,endpoint=ref.name,**z.summary,
                               **coverage(d,ref,z,len(cells[k]))))
            if ref.name=="SwissTrees":
                units.extend(dict(medium=medium,cell=k,unit=i,tp=int(t),fp=int(f),fn=int(n))
                             for i,(t,f,n) in enumerate(z.counts))
        for term,(a,b) in MOVES.items():
            changes.append(dict(medium=medium,endpoint=ref.name,contrast=term,**raw[term],
                                **results[b].change(results[a])))
    return dict(audit=audit,scores=scores,units=units,moves=changes)


def run(name):
    _,medium = name.split("-")
    if task_cpus()!=1 or medium not in STRATA:
        raise ValueError("Unexpected allocation or study")
    root = REC/"results"/name
    root.mkdir()
    log = {}
    pins = verify()
    with timed(log,"validation"):
        if supplied.design()!=records("R818_plan"):
            raise ValueError("Guide protocol changed")
        control = supplied.demand.checked("R819")
        audit, = rows(control/"guides.tsv")
        if (audit["tested_files"]!=audit["same_files"]
                or read(control/"verified.json")["script"]!=digest(supplied.__file__)):
            raise ValueError("Positive control not verified")
        d = native.study.dataset("qfo")
    with timed(log,"readback"):
        tables = panel(d,medium)
        for k,items in tables.items():
            table(root/(k+".tsv"),items)
    write(root/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=medium,clock=log,pins=pins,
           script=digest(__file__),protocol=supplied.LOCK,control=digest(control/"verified.json"),
           files={p.name:digest(p) for p in root.glob("*.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
