"""R060. Combine localized copy, complementarity and root interventions without relabeling truth."""
import argparse
import os
import time

import numpy as np
from common import REC,digest,timed,write
from reference import Dataset
from report import table
from root_family import consistent
from screen_combine import cache,install
from screen_conflicts import remove
from screen_graft import plus
from screen_inparalogs import addition
from screen_islands import controls
from screen_coherent import seed_evidence,identical,policies
from screen_sparse import tests
from screen_support import coalesce
from scores import Outcome,group_stats,fragmentation
from scope import composition
from core_repair import rules
from adaptive_join import features,adaptive,designs
from clades import assign,prep,policies as veto_rules


def root_choices(d,can,phy,old):
    """All these policies preserve the existing partition."""
    yield "original",old,0
    control=cache(d,"R033c","control")
    for name in ("midpoint","min_variance"):
        alt=cache(d,"R033c",name)
        eligible=consistent(can,phy,alt["groups"])
        keys=alt["keys"]
        add=np.setdiff1d(keys,control["keys"],assume_unique=True)
        loss=np.setdiff1d(control["keys"],keys,assume_unique=True)
        a=eligible[can[add//d.n]]
        z=eligible[can[loss//d.n]]
        if name=="midpoint":
            replace=[addition(r,remove(r,b,loss[z]),add[a]) if r.qfo else b
                     for r,b in zip(d.refs,old)]
            yield "equal",replace,int(a.sum())-int(z.sum())
        x,y=np.divmod(add,d.n)
        extra=add[phy[x]==phy[y]]
        yield name+"_add",[addition(r,b,extra) if r.qfo else b for r,b in zip(d.refs,old)],len(extra)


def patches(d,mode,pre,seq,can,g):
    x,y,w,ratio=seed_evidence(d)
    basis=seq if mode=="seq" else can
    selected=["mutual","inparalog"] if mode=="seq" else ["5copy-0-dense","5gap-0-dense","clique","d100g05c15l75",
                      "d50g05c0l75","d75g05c0l75","50_15_specific","75_0_relaxed"]
    family={p.name:(p,0.) for p in rules()}
    family.update({p.name:(p,t) for p,t in policies()})
    stiff={p.name:p for p in veto_rules()}
    expanded=prep(d.sp,basis,x,y,w,ratio)
    for label in selected:
        if label in family:
            p,t=family[label]
            clusters=identical((pre,basis),d.sp,x,y,w,ratio,p,t)
        else:
            clusters=assign(expanded,stiff[label])
        if not all(len(block)==len(set(d.sp[list(block)])) for block in clusters):
            raise ValueError("A recovered cluster contains duplicates")
        yield label,install(g,clusters)


def joins(groups,sp,data,lengths,mode):
    size,rich,high,masks=composition(groups,sp)
    params={v.name:v for v in tests()}
    config={"seq":("margin_similar","margin_selected","either_many"),
            "phy":("either_strong","either_matched","margin_matched")}
    for name in config[mode]:
        yield name,coalesce(groups,masks,size,rich,data,lengths,params[name])[:2]
    if mode=="phy":
        view=features(groups,size,rich,high,data,lengths)
        for p in designs():
            if p.name in ("leaf_ordinary_matched","average_ordinary_matched","two_ordinary_matched",
                          "single_ordinary_similar","single_ordinary_peers"):
                yield p.name,adaptive(groups,masks,size,data,view,p)[:2]


def run(d,dest,clock,source,amount,limited=False):
    with timed(clock,"base"):
        pre,seq,can,phy,before=controls(d)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        native0=len(np.load(REC/f"results/R002-{d.name}/pairs.npy",mmap_mode="r"))
        closure=group_stats(phy,d.sp)["cross_pairs"]
        roots=list(root_choices(d,can,phy,before["phy"]))
    rows=[]
    for mode,g in (("phy",phy),("seq",seq)):
        with timed(clock,mode+"_split"):
            options=dict(patches(d,mode,pre,seq,can,g))
            if limited and mode=="phy":
                options={k:v for k,v in options.items() if k in ("5copy-0-dense","5gap-0-dense","d100g05c15l75")}
            trees=roots if mode=="phy" else [("original",before["seq"],0)]
            data=cache(d,source,mode+str(amount))
        with timed(clock,mode+"_score"):
            for name,(new,mask) in joins(g,d.sp,data,lengths,mode):
                for change,(groups,affected) in options.items():
                    t,c=time.monotonic(),time.process_time()
                    if np.any(affected&mask):
                        raise ValueError("Overlapping genes")
                    joint=np.where(affected,groups,new)
                    changed=affected|mask
                    stats=group_stats(joint,d.sp)
                    n=stats["cross_pairs"]+(native0-closure if mode=="phy" else 0)
                    frags=[fragmentation(r,joint) for r in d.refs]
                    for tree,original,dn in trees:
                        label=f"{amount}:{name}:{change}:{tree}"
                        results=[]
                        for r,b,base,frag in zip(d.refs,original,before[mode],frags,strict=True):
                            if r.qfo and mode=="phy":
                                after=plus(r,b,g,joint,changed)
                            else:
                                after=Outcome(r,groups=joint)
                            diff=after.change(base)
                            results.append((diff["added_tp"],diff["added_fp"],diff["lost_tp"],diff["removed_fp"]))
                            rows.append(dict(experiment=label,mode=mode,endpoint=r.name,**after.summary,**diff,
                                     **stats,native=n+dn,**frag,wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
                        print(mode,label,results,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          code=digest(__file__),source=source,amount=amount,limited=limited,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--source",default="R026")
    p.add_argument("--amount",default=3,type=int)
    p.add_argument("--limited",action="store_true")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.source,args.amount,args.limited)
