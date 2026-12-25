"""Conditional prediction with original component calls preserved, plus supported cross-calls."""
import argparse
import os
import resource
import time

from Bio import Phylo
import numpy as np

from orthohmm.phylogeny import canonical_species_name
from common import REC, PHY, digest, read, timed, write
from bridge import composition, direct
from graft import ancestral_table, locations, variants, extend
from reference import Dataset, group_pairs
from report import table
from scores import Outcome
from screen_bridge import get_hits
from screen_islands import controls


def mapping(d):
    tree=Phylo.read(d.out / PHY / "species_tree.rooted.nwk","newick")
    species={}
    for path in (d.root/"input").iterdir():
        with path.open() as f:
            gene=next(r for r in f if r.startswith(">"))[1:].split()[0]
        species[int(d.sp[d.ids[gene]])]=canonical_species_name(path.name)
    return ancestral_table(tree,species)


def plus(ref,original,groups,new,changed):
    pred=original.pred|(ref.eligible&(new[ref.x]==new[ref.y])&(groups[ref.x]!=groups[ref.y]))
    if ref.macro:
        return Outcome(ref,pred=pred)
    extra=ref.vgnc_negatives((a,b) for a,b in group_pairs(new,(i for i in ref.selected if changed[i]))
                             if groups[a]!=groups[b])
    return Outcome(ref,pred=pred,fp=original.fp | extra)


def run(d,hits,clock,dest):
    with timed(clock,"base"):
        pre,seq,can,phy,before=controls(d)
        lca=mapping(d)
    allrows=[]
    for mode,groups in (("seq",seq),("phy",phy)):
        with timed(clock,"data_"+mode):
            size,rich,copy,masks=composition(groups,d.sp)
            loc=locations(groups,d.sp,len(size),lca)
            v=direct(groups,pre,d.sp,hits,allow_multiple=True)
            # Previously split-off satellites or root groups are not rejoined
            # to the same source family. Keep complete post-tree families.
            if mode=="phy":
                full=(np.bincount(can)[can]==size[groups])
                use=full[v["x"]]&full[v["y"]]
                v={k:w[use] for k,w in v.items()}
            np.savez(dest/f"{mode}.npz",**v)
            print(mode,len(v["x"]),int(v["reciprocal"].sum()),flush=True)
        with timed(clock,"scores_"+mode):
            for rule in variants(mode=="phy"):
                w,c=time.monotonic(),time.process_time()
                new,changed,n,delta=extend(groups,masks,size,v,rule,loc,lca)
                w,c=time.monotonic()-w,time.process_time()-c
                results=[]
                for r,original in zip(d.refs,before[mode]):
                    after=plus(r,original,groups,new,changed) if r.qfo and mode=="phy" else Outcome(r,groups=new)
                    diff=after.change(original)
                    if diff["lost_tp"] or diff["removed_fp"]:
                        raise ValueError("Lost a prior call")
                    results.append((diff["added_tp"],diff["added_fp"]))
                    allrows.append(dict(experiment=rule.name,mode=mode,endpoint=r.name,
                        **after.summary,**diff,new_pairs=n,affected=int(changed.sum()),group_delta=-delta,
                        wall_s=w,cpu_s=c,process_hwm_kib=resource.getrusage(0).ru_maxrss))
                print(mode,rule.name,n,results,flush=True)
    return allrows


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("run")
    parser.add_argument("--extra",type=int,default=0)
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"input"):
        d=Dataset(args.dataset)
        h=get_hits(d,args.extra)
    rows=run(d,h,clock,dest)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        extra=args.extra,script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))
