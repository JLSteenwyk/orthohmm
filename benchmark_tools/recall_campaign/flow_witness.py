"""R235. Independent third-taxon corroboration of tree-supported recovery proposals."""
import os
import sys

import numpy as np
from numba import njit

from flow_score import rec
from common import REC,digest,write,timed
from screen_combine import cache
from stress_cli import validate
from teacher_data import Input
from report import table


@njit(cache=True)
def unique(sp,h,x,taxon):
    i=rec._find(sp,h,x,taxon)
    return h.target[i] if i>=0 and h.score[i]>h.runner_up[i] else -1


@njit(cache=True)
def witnesses(sp,g,h,keys):
    # Only exact, unique leaders. One count per third taxon, not per common neighbor.
    output=np.zeros((len(keys),9),np.int16)
    for row,key in enumerate(keys):
        x,y=key//len(g),key%len(g)
        a,b=sp[x],sp[y]
        direct=int(unique(sp,h,x,b)==y)+int(unique(sp,h,y,a)==x)
        output[row,0]=direct
        i,stop=h.offsets[x],h.offsets[x+1]
        j,end=h.offsets[y],h.offsets[y+1]
        while i<stop and j<end:
            u,v=h.target[i],h.target[j]
            t,s=sp[u],sp[v]
            if t<s:
                i+=1
                continue
            if t>s:
                j+=1
                continue
            both=h.score[i]>h.runner_up[i] and h.score[j]>h.runner_up[j]
            i+=1
            j+=1
            if not both or t==a or t==b:
                continue
            if u==v:
                output[row,1]+=1
                external=g[u]!=g[x] and g[u]!=g[y]
                output[row,2]+=int(external)
                if unique(sp,h,u,a)==x and unique(sp,h,u,b)==y:
                    output[row,3]+=1
                    output[row,4]+=int(external)
                continue
            output[row,5]+=1
            if unique(sp,h,u,a)!=x or unique(sp,h,v,b)!=y:
                continue
            output[row,6]+=1
            if direct==2 and unique(sp,h,u,b)==y and unique(sp,h,v,a)==x:
                output[row,7]+=1
            if g[u]!=g[x] and g[v]!=g[y]:
                output[row,8]+=1
    return output


def run(name,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        d=Input(name)
        g=cache(d,"R135","phy")["groups"]
        z=cache(d,"R224","evidence")
        prior=cache(d,"R201","prior")
        h=rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        use=z["local"].any(axis=1)
        keys=z["keys"][use]
        if d.sp.max()>=32767 or (g[keys//d.n]==g[keys%d.n]).any():
            raise ValueError("Invalid comparison")
    with timed(clock,"scan"):
        counts=witnesses(d.sp,g,h,keys)
        if not np.array_equal((z["margin"][use]>0).sum(axis=1),counts[:,0]):
            raise ValueError("Unique leader disagreement")
        if (counts[:,7]>counts[:,6]).any() or np.any((counts[:,7]>0)&(counts[:,0]!=2)):
            raise ValueError("Invalid quartet")
        np.savez_compressed(dest/"witness.npz",keys=keys,counts=counts)
        report=[]
        for channel,mask in (("all",np.ones(len(keys),bool)),
                  ("both",counts[:,0]==2),("neither",counts[:,0]==0)):
            report.append(dict(scope=channel,pairs=int(mask.sum()),
                **{label:int(np.count_nonzero(counts[mask,k])) for k,label in enumerate(("one_or_both",
                     "shared","external","reciprocal","reciprocal_external","different","counter",
                     "oriented","counter_other"),0)}))
        table(dest/"patterns.tsv",report)
    write(dest/"verified.json",dict(dataset=name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
