"""R087. Is the species marker failure attributable to prefilter truncation?"""
import argparse
import itertools
import os

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden

from common import REC,HERE,WORKING,digest,labels,read,read_groups,timed,task_cpus,verify,write
from panel import rows
from reference import packed,contains
from report import table
from rescue_search import SpeciesSequences,en,evaluate
from orthohmm.accuracy import load_accuracy_checkpoint


def components(groups,sp):
    """Label connected sets in the bipartite taxon/single-copy-family graph."""
    roots=np.arange(int(max(sp))+1)
    for genes in groups:
        v=sp[np.array(genes)]
        if len(v)!=len(set(v)):
            continue
        roots[np.isin(roots,roots[v])]=roots[v].min()
    return roots


def estimate(case):
    folder=REC/"results/R034c-dev"/case
    stage=folder/"phy"
    base=stage/"out"/WORKING
    n,sp,x,y,s=load_accuracy_checkpoint(base/"high_sensitivity_checkpoint")
    sp,x,y,s=map(np.asarray,(sp,x,y,s))
    ids={g:i for i,g in enumerate(n)}
    can=list(read_groups(base/"phylogeny_candidate_superfamilies.txt",ids))
    component=components(can,sp)
    ncomp=len(np.unique(component))
    if ncomp<2:
        raise ValueError("No marker connectivity failure")
    sets=[SpeciesSequences.from_fasta(f,f.name) for f in sorted((stage/"input").iterdir())]
    global_ids=[np.array([ids[g] for g in batch.ids]) for batch in sets]
    ntrials=0
    q,t,w=[],[],[]
    for (a,i),(b,j) in itertools.permutations(zip(sets,global_ids),2):
        if not (sp[i]==sp[i[0]]).all() or not (sp[j]==sp[j[0]]).all():
            raise ValueError("Wrong labels")
        if component[sp[i[0]]]==component[sp[j[0]]]:
            continue
        candidates=np.tile(np.arange(len(j),dtype=np.int32),(len(i),1))[:,:,None]
        u,v,_,r,nt=evaluate(a,b,candidates,task_cpus())
        ntrials+=nt
        q.extend(i[u])
        t.extend(j[v])
        w.extend(r/np.sqrt(a.lengths[u].astype(float)*b.lengths[v]))
    q,t,w=np.asarray(q,int),np.asarray(t,int),np.asarray(w)
    key=q*len(ids)+t
    existing=component[sp[x]]!=component[sp[y]]
    original=x[existing].astype(np.int64)*len(ids)+y[existing]
    sort=np.argsort(key)
    match=np.searchsorted(key[sort],original)
    if (not np.array_equal(key[sort][match],original) or not np.array_equal(w[sort][match],s[existing])):
        raise ValueError("Missing hits or nonidentical scores")
    # Use truth only after enumeration, to characterize whether any link is usable.
    from sim_cli import ARCHIVE,sim,case_inputs
    row=next(r for r in sim.cases(ARCHIVE) if f"{r['condition']}_{r['seed']}"==case)
    _,truth,_,_,_=case_inputs(row,"dev")
    pos=np.array(sorted(min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b])
                               for a,b in truth["ortholog_pairs"]),np.int64)
    valid=contains(pos,packed(q,t,len(ids)))
    mutual=contains(key[sort],t*len(ids)+q)
    record=dict(case=case,components=ncomp,attempted=ntrials,original=len(original),
                significant=len(q),undirected=len(np.unique(packed(q,t,len(ids)))),
                true_directions=int(valid.sum()),bidirectional=int(mutual.sum())//2,
                true_bidirectional=int((mutual&valid).sum())//2)
    return record,dict(x=q,y=t,scores=w)


def run(dest):
    verify()
    clock={}
    data=[]
    for r in rows(HERE/"R034_scores.tsv"):
        if r["status"]!="no_connected_markers":
            continue
        with timed(clock,r["case"]):
            result,ev=estimate(r["case"])
            data.append(result)
            np.savez(dest/(r["case"]+".npz"),**ev)
            print(result)
    table(dest/"ceiling.tsv",data)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="dev",code=digest(__file__),
        clock=clock,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    run(dest)
