"""R230. Profile nomination, alignment and competition attribution on development sets."""
import sys
import os

import numpy as np
import profile_columns as col
from profile_capacity import attributes
from common import REC,write,digest,timed,read
from reference import Dataset,contains
from screen_combine import cache
from screen_graft import mapping
from report import table
from scores import Outcome


def margin(n,x,y,values,enabled):
    # Signed best-vs-best-rival gaps for each direction. A tie is ineligible.
    maximum=np.zeros(n,float)
    for i in (x,y):
        np.maximum.at(maximum,i[enabled],values[enabled])
    rival=np.zeros(n,float)
    ties=np.zeros(n,int)
    for i in (x,y):
        win=enabled&(values==maximum[i])
        use=enabled&~win
        np.maximum.at(rival,i[use],values[use])
        ties+=np.bincount(i[win],minlength=n)
    rival[ties>1]=maximum[ties>1]
    return np.column_stack([np.where(enabled&(values==maximum[i])&(values>0),
                1.-rival[i]/np.maximum(values,1.e-15),-1.) for i in (x,y)])


def pair_features(group,sp,prior,lca,bank,z,score):
    if len(score)!=len(z["a"]) or score.shape!=(len(score),6):
        raise ValueError("Missing scores")
    t=attributes(group,sp,lca,prior)
    root=bank["source"]
    for key in ("masks","size","high","taxa"):
        if not np.array_equal(t[key][root],bank[key]):
            raise ValueError("Profile metadata inconsistent with family")
    a,b=z["a"],z["b"]
    x,y=root[a],root[b]
    gene_pairs=x.astype(np.int64)*len(group)+y
    if np.any(x>=y) or np.any(np.diff(gene_pairs)<=0):
        raise ValueError("Invalid ordering")
    overlap=np.any(t["masks"][x]&t["masks"][y],axis=1)
    if not np.array_equal(overlap,z["overlap"]):
        raise ValueError("Different taxa")
    left,right=t["loc"][x],t["loc"][y]
    ancestor=lca[left,right]
    separate=(ancestor!=left)&(ancestor!=right)
    simple=t["full"][x]&t["full"][y]
    eligible=t["size"][x]+t["size"][y]<=300
    rank=z["ranks"]
    match=rank<=col.K
    reciprocal=(match[:,::2].any(axis=1)&match[:,1::2].any(axis=1))
    both=match[:,:2].any(axis=1)&match[:,2:].any(axis=1)
    la,lb=bank["length"][a],bank["length"][b]
    geom=np.sqrt(la.astype(float)*lb)
    longest=np.maximum(la,lb)
    data=dict(x=x,y=y,key=gene_pairs,overlap=overlap,separate=separate,simple=simple,
        eligible=eligible,max_per_taxon=np.maximum(t["high"][x],t["high"][y]),
        reciprocal=reciprocal,both=both,top_one=(rank==1).any(axis=1),
        raw=score[:,0]/128,reverse=score[:,2]/128,sequence=score[:,4]/128,
        ratio=np.minimum(la,lb)/longest,geomean=geom,
        coverage=score[:,1]/longest,seq_coverage=score[:,5]/longest,
        effective=np.minimum(bank["effective"][a],bank["effective"][b]))
    all_edges=np.ones(len(x),bool)
    for label,cost in (("raw",data["raw"]),("excess",np.maximum(0,data["raw"]-data["reverse"])),
                       ("seq",data["sequence"])):
        data[label+"_normalized"]=cost/geom
        for scope,use in (("all",all_edges),("disjoint",~overlap),("overlap",overlap)):
            gaps=margin(len(root),a,b,cost/geom,use)
            data[scope+"_"+label]=gaps.min(axis=1)
    return data


def choices(z,scope):
    domain=z["overlap"] if scope=="overlap" else ~z["overlap"]
    active=domain&z["eligible"]
    yield "nominated",active
    yield "top_one",active&z["top_one"]
    yield "both_words",active&z["both"]
    yield "reciprocal_seed",active&z["reciprocal"]
    for label,measure,coverage in (("raw",z["raw"],z["coverage"]),
                ("seq",z["sequence"],z["seq_coverage"]),
                ("excess",z["raw"]-z["reverse"],z["coverage"])):
        ok=active&(measure>=20)
        yield label+"_20",ok
        yield label+"_50",ok&(measure>=50)
        half=ok&(coverage>=.5)
        yield label+"_half",half
        best=z[scope+"_"+label]>0
        yield label+"_reciprocal",ok&best
        yield label+"_half_reciprocal",half&best
        yield label+"_whole",half&(z["all_"+label]>0)
        yield label+"_conservative",half&best&(z["simple"]|z["separate"])


def audit(d,g,prior,z):
    for ref in d.refs:
        before=Outcome(ref,pairs=prior) if ref.qfo else Outcome(ref,groups=g)
        missing=np.flatnonzero(ref.positive&~before.pred&ref.eligible&(g[ref.x]!=g[ref.y]))
        x,y=g[ref.x[missing]],g[ref.y[missing]]
        target=np.minimum(x,y).astype(np.int64)*d.n+np.maximum(x,y)
        for scope in ("disjoint","overlap"):
            for tag,use in choices(z,scope):
                f=before.pred.copy()
                seen=contains(z["key"][use],target)
                f[missing[seen]]=True
                hyp=Outcome(ref,pred=f,fp=before.fp)
                yield dict(endpoint=ref.name,scope=scope,policy=tag,candidates=int(use.sum()),
                   possible_tp=int(seen.sum()),possible_dr=hyp.score[1]-before.score[1],
                   possible_df=hyp.score[2]-before.score[2])


def run(d,dest):
    col.bank.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        src=cache(d,"R135","phy")
        library,_=col.bank.load(d.name)
        z=col.verified(d.name)
        folder=REC/f"results/R229-{d.name}"
        evidence=folder/"scores.npy"
        labels=read(folder/"verified.json")
        if (labels["files"][evidence.name]!=digest(evidence) or
                labels["nomination"]!=digest(REC/f"results/R228-{d.name}/verified.json")):
            raise ValueError("Modified profile evidence")
        scores=np.load(evidence)
        lca=mapping(d)
    with timed(clock,"competition"):
        data=pair_features(src["groups"],d.sp,src["keys"],lca,library,z,scores)
        np.savez_compressed(dest/"features.npz",**data)
    with timed(clock,"ceiling"):
        table(dest/"ceiling.tsv",list(audit(d,src["groups"],src["keys"],data)))
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__),source=digest(folder/"verified.json"),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
