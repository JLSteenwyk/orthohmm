"""R051. Test agreement of extra reconciliations, guide structure and copy-specific evidence."""
import argparse
import os
import time

import numpy as np
from common import REC,digest,timed,write
from reference import Dataset,contains,packed
from report import table
from screen_combine import cache
from screen_islands import controls
from screen_inparalogs import addition
from score_shadow import validated


def aligned(array,keys,field,fill=0.):
    """Gather an auxiliary sorted table into the union, guarding missing and empty data."""
    ix=np.searchsorted(keys,array["keys"])
    if not np.array_equal(keys[ix],array["keys"]):
        raise ValueError("Unexpected evidence")
    values=np.full(len(keys),fill,dtype=array[field].dtype)
    values[ix]=array[field]
    return values


def combine(groups,field):
    runs=[validated(REC/f"results/{code}-qfo") for code in groups]
    if field=="pairs":
        return np.sort(np.concatenate([s["pairs"] for s in runs]))
    if field=="high":
        return np.sort(np.concatenate([s["pairs"][s["high"]] for s in runs]))
    raise ValueError(field)


def sources(d,mafft,famsa,can):
    a=combine(mafft,"pairs")
    b=combine(famsa,"pairs")
    hi=np.union1d(combine(mafft,"high"),combine(famsa,"high"))
    raw=cache(d,"R038","guide")
    mix=cache(d,"R039","guide")
    x=cache(d,"R009","edges")
    isolated=np.bincount(can)[can]==1
    take=isolated[x["x"]]&isolated[x["y"]]
    rb=packed(x["x"][take],x["y"][take],d.n)
    keys=np.unique(np.concatenate((a,b,rb,raw["keys"],mix["keys"])))
    h=aligned(raw,keys,"height")
    v=aligned(mix,keys,"height")
    data=dict(keys=keys,mafft=contains(a,keys),famsa=contains(b,keys),
              high=contains(hi,keys),direct=h,diffusion=v,rbh=contains(np.sort(rb),keys))
    for label,values in zip(("score","gap","copy","agree","conflict"),x["evidence"][take].T):
        data[label]=aligned({"keys":rb,"field":values},keys,"field",-np.inf)
    return data


def choices(data):
    a,b,h=data["mafft"],data["famsa"],data["high"]
    r,m=data["direct"]>0,data["diffusion"]>0
    rb=data["rbh"]
    agree=data["agree"]>data["conflict"]
    copies=data["copy"]>=0.
    gap=data["gap"]>=.05
    for label,s in (("mafft",a),("famsa",b),("both",a&b),("high",h),("either",a|b),
                    ("mafft_guide",a&m),("both_guide",a&b&m),
                    ("tree_guide",(a|b)&m),("guides",m&r),("guide",m),
                    ("high_guide",h&m),("three",(a&b&(r|m))|((a|b)&r&m))):
        for key,use in (("all",s),("rbh",s&rb),("unique",s&gap),("friends",s&agree),
                        ("specific",s&copies),("margin",s&gap&copies),
                        ("supported",s&(copies|agree)),("close",s&((data["gap"]>=.15)|copies)),
                        ("mixed",(s&rb)|(a&b&r&m&h)),("sparse",s&rb&(data["conflict"]<=1))):
            yield label+"_"+key,use


def run(d,dest,clock,large):
    with timed(clock,"inputs"):
        pre,seq,can,phy,before=controls(d)
        source=sources(d,["R027"]+["R047"]*large,["R010"]+["R036"]*large,can)
        keys=source["keys"]
        if not np.all(np.diff(keys)>0):
            raise ValueError("Nonunique calls")
        x,y=np.divmod(keys,d.n)
        avail=np.bincount(can)[can]==1
        if not np.all((pre[x]==pre[y])&avail[x]&avail[y]&(d.sp[x]!=d.sp[y])):
            raise ValueError("Invalid isolated-family signal")
        np.savez(dest/"support.npz",**source)
    rows=[]
    with timed(clock,"screen"):
        for name,include in choices(source):
            t,c=time.monotonic(),time.process_time()
            extra=keys[include]
            results=[]
            for ref,origin in zip(d.refs,before["phy"]):
                after=addition(ref,origin,extra)
                diff=after.change(origin)
                results.append((diff["added_tp"],diff["added_fp"]))
                rows.append(dict(experiment=name,mode="phy",endpoint=ref.name,**after.summary,**diff,
                                 new_pairs=len(extra),wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
            print(name,len(extra),results,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          code=digest(__file__),large=large,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    p.add_argument("--include-large",action="store_true")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset("qfo")
    run(d,dest,clock,args.include_large)
