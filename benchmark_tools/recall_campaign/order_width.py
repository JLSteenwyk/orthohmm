"""R498. Diagnostic band sensitivity without turning pair detection into inference."""
import os
import random
import sys
import numpy as np

import order_trace as trace
import widen_fragments as probe
from common import HERE,REC,WORKING,digest,read,task_cpus,timed,write
from panel import rows
from partial_review import source
from reference import contains
from report import table

design,order,sim=trace.design,trace.order,trace.sim
BANDS=(64,192,0)


def universe(hist,index,sp):
    blocks=[]
    seen=set()
    for locus in hist:
        members=np.array(sorted(index[g] for g in locus["origins"]),np.int64)
        if not len(members) or seen.intersection(members):
            raise ValueError("Invalid locus")
        seen.update(members)
        x,y=np.triu_indices(len(members),1)
        a,b=members[x],members[y]
        keep=sp[a]!=sp[b]
        blocks.append(a[keep]*len(sp)+b[keep])
    if len(seen)!=len(sp):
        raise ValueError("Unmapped locus")
    return np.sort(np.concatenate(blocks))


def support(x,y,threshold):
    return (x<threshold)|(y<threshold),(x<threshold)&(y<threshold)


def assess(values,wanted,sp,positive,flag):
    x,y=np.divmod(wanted,len(sp))
    reverse=y*len(sp)+x
    u,v=(np.searchsorted(values["keys"],k) for k in (wanted,reverse))
    if not np.array_equal(values["keys"][u],wanted) or not np.array_equal(values["keys"][v],reverse):
        raise ValueError("Unpaired HMM probes")
    exposure=flag[x]+flag[y]
    control=None
    for band in BANDS:
        e=values[f"e{band}"]
        signal=values[f"score{band}"]
        if np.any(signal<values["score64"]):
            raise ValueError("Non-monotone scores")
        either,both=support(e[u],e[v],1e-4)
        adjusted,two=support(e[u],e[v],1e-4/len(BANDS))
        if control is None:
            control=either
        for shift in (0,1,2):
            for category,name in ((positive,"positive"),(~positive,"paralog")):
                include=category&(exposure==shift)
                if not include.any():
                    continue
                yield dict(affected=shift,truth=name,band=band,pairs=int(include.sum()),
                    any_direction=int(either[include].sum()),both=int(both[include].sum()),
                    adjusted=int(adjusted[include].sum()),adjusted_both=int(two[include].sum()),
                    additional_any=int((either&include&~control).sum()),
                    median_weaker_score=float(np.median(np.minimum(signal[u],signal[v])[include])))


def database(phy):
    gene_ids,sp,*hits=sim.trial.load_accuracy_checkpoint(phy/"out"/WORKING/"high_sensitivity_checkpoint")
    index={g:i for i,g in enumerate(gene_ids)}
    lengths=np.empty(len(sp),np.int32)
    store=sim.trial.SequenceStore.from_fasta_directory(phy/"input",sorted(p.name for p in (phy/"input").iterdir()))
    for _,g,size in store.get_gene_lengths():
        lengths[index[g]]=size
    return sim.sequences(phy,lengths),index,np.asarray(sp,np.int32),hits


def run(dest,i):
    probe.validate()
    ds=f"x24p{i}"
    row,=(r for r in rows(HERE/"R497b_jobs.tsv") if r["dataset"]==ds)
    previous=REC/f"results/R497b-{ds}"
    prior=source(previous,row["sha256"])
    data=REC/f"results/R486-{ds}"
    proof=source(data,prior["input"])
    cases,stamp=order.trial.inputs(24,i)
    if proof["source"]!=stamp or prior["hmm"]!=digest(probe.prior.__file__):
        raise ValueError("Different reference")
    seed=design.SEEDS[i]
    hist=read(design.ROOT/str(seed)/"histories.json")
    changed,_=design.mark(design.model.tree(24,random.Random(seed)),hist,seed)
    exp={(r["affected"],k):int(r[k]) for r in rows(previous/"stages.tsv") if r["taxa"]=="24"
         and r["stage"]=="hmm_full" and r["kind"]=="all" for k in ("plain","moved","pairs")}
    dest.mkdir()
    clock,records={},[]
    for item in (v for v in cases if v["taxa"]==24):
        name=item["context"]
        tag=item["parent"]
        with timed(clock,name):
            db,index,sp,(q,t,s)=database(data/tag/"control_phy")
            wanted=universe(hist,index,sp)
            flag=np.array([g in changed for g in db.ids],np.int8)
            pairs=np.array(sorted(min(index[x],index[y])*len(sp)+max(index[x],index[y])
                    for x,y in read(item["truth"])["ortholog_pairs"]),np.int64)
            positive=contains(pairs,wanted)
            if int(positive.sum())!=len(pairs):
                raise ValueError("Not all true pairs represented")
            scores=probe.score(db,sp,wanted,task_cpus(),BANDS)
            probe.prior.verify_overlap(len(sp),dict(keys=scores["keys"],score=scores["score64"]),
                                        dict(x=q,y=t,score=s))
            for z in assess(scores,wanted,sp,positive,flag):
                if z["band"]==64 and z["truth"]=="positive":
                    shift=str(z["affected"])
                    if z["pairs"]!=exp[shift,"pairs"] or z["any_direction"]!=exp.pop((shift,name)):
                        raise ValueError("R497b mismatch")
                records.append(dict(seed=seed,context=name,**z))
            np.savez_compressed(dest/(name+".npz"),**scores)
    if any(k!="pairs" for _,k in exp):
        raise ValueError("Missing treatment")
    table(dest/"probe.tsv",records)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),engine=digest(probe.__file__),source=row["sha256"],
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
