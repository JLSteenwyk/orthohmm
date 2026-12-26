"""R091/2. Build new family HMMs, nominate a missing-taxon homolog from each consensus."""
import argparse
import os
import time

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.search import profile_expansion as pe
from orthohmm.search.sequences import SpeciesSequences

from common import HERE,REC,digest,timed,task_cpus,write,read
from check_secondary import prepare
from maskpilot import scorer
from scope import composition


def labels(groups,sp):
    size,taxa,high,masks=composition(groups,sp)
    # Profiles are not fit to held-out organisms in each target search.
    use=(size>=2)&(size<=200)&(taxa>=2)&(taxa<=sp.max())
    idx=np.flatnonzero(use[groups])
    idx=idx[np.argsort(groups[idx],kind="stable")]
    code,start=np.unique(groups[idx],return_index=True)
    return code,np.split(idx,start[1:]) if len(idx) else [],masks


def run(d,clock,dest,weight,ref):
    cpu=task_cpus()
    with timed(clock,"load"):
        chk,db,sp,targets=prepare(d)
        base=REC/f"results/{ref}-{d}"
        if digest(base/"seq.npz")!=read(base/"verified.json")["files"]["seq.npz"]:
            raise ValueError("Reconstruction changed")
        g=np.load(base/"seq.npz")["groups"]
        group,clusters,masks=labels(g,sp)
        if not len(clusters):
            raise ValueError("No eligible families")
        choose=scorer(REC/"mask1.so",6,32)
        print("refit",len(clusters),len(g))
    with timed(clock,"build"):
        hmm=pe.build_cluster_profiles(clusters,db.ids,db,"BLOSUM62",cpu,
            min_cluster_size=2,gene_to_species=sp,min_species_count=2,sequence_weighting=weight)
        keys,packed=pe._pack_profiles(hmm)
        lengths,offsets,emissions,consensus,insert,trans=packed
        effective=np.array([hmm[i].effective_sequence_count for i in keys])
        del hmm
        src=group[keys]
        print("profiles",len(src),int(lengths.sum()),"positions")
    parts=[]
    metrics=[]
    with timed(clock,"search"):
        params=pe.get_ka_params("BLOSUM62")
        total=int(db.lengths.sum())
        for target,ids in targets:
            t=time.monotonic()
            tax=int(sp[ids[0]])
            sel=np.flatnonzero((masks[src,tax//64]&(np.uint64(1)<<np.uint64(tax%64)))==0)
            q=SpeciesSequences("consensus",range(len(sel)),consensus,offsets[sel],lengths[sel])
            best=choose(q,target,cpu)
            j=np.flatnonzero(best>=0)
            pairs=np.column_stack((sel[j],best[j])).astype(np.int32)
            c=time.monotonic()
            raw=pe._score_profile_pairs(emissions,insert,trans,offsets,lengths,target,pairs,64,cpu)
            x,y=pairs.T
            space=int(target.lengths.sum())
            e=pe.batch_estimate_evalues(raw,lengths[x],space,*params)
            whole=pe.batch_estimate_evalues(raw,lengths[x],total,*params)
            norm=raw/np.sqrt(lengths[x].astype(float)*target.lengths[y])
            ratio=np.minimum(lengths[x],target.lengths[y])/np.maximum(lengths[x],target.lengths[y])
            use=e<1e-4
            parts.append(tuple(v[use] for v in (src[x],ids[y],e,whole,norm,ratio,effective[x])))
            stat=dict(taxon=tax,queries=len(sel),scored=len(j),significant=int(use.sum()),
                      rank=c-t,wall=time.monotonic()-t)
            print(stat,flush=True)
            metrics.append(stat)
        fields=("source","target","e","global_e","score","length","effective")
        out={key:np.concatenate(v) for key,v in zip(fields,zip(*parts))}
        if not np.all(np.isfinite(out["score"])):
            raise ValueError("Nonfinite score")
        np.savez(dest/"hits.npz",**out)
    write(dest/"verified.json",dict(dataset=d,job=os.environ["SLURM_JOB_ID"],clock=clock,cpu=cpu,
         code=digest(__file__),profile=digest(pe.__file__),app=str(pe.__file__).split("/")[-4],ref=ref,
         weight=weight,lib=digest(HERE/"maskpilot.c"),stats=metrics,profiles=len(src),
         files={"hits.npz":digest(dest/"hits.npz")}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--weight",default="none")
    p.add_argument("--ref",default="R083")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    run(args.dataset,{},dest,args.weight,args.ref)
