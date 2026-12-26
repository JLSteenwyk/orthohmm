"""R240. Assess competing anchors for whole connected components of native calls."""
import os
import sys

import numpy as np
from numba import njit

from atomic_groups import split,rec,validate
from common import REC,digest,write,timed
from scope import composition
from report import table
from screen_combine import cache
from teacher_data import Input


def anchors(g,sp,atom):
    n=len(g)
    size,taxa,_,_=composition(atom,sp)
    members=np.flatnonzero(size)
    j=members[np.lexsort((members,-taxa[members],-size[members],g[members]))]
    labels,start=np.unique(g[j],return_index=True)
    core=np.full(n,-1,np.int32)
    core[labels]=j[start]
    if not np.array_equal(g[core[g]],g):
        raise ValueError("Missing anchor")
    return core,atom==core[g],np.bincount(atom,minlength=n),np.bincount(g,minlength=n)


@njit(cache=True)
def reciprocal(sp,leaders,x,y):
    out=np.zeros(len(x),np.bool_)
    for i in range(len(x)):
        q,t=x[i],y[i]
        j=rec._find(sp,leaders,t,sp[q])
        if j>=0 and leaders.target[j]==q and leaders.score[j]>leaders.runner_up[j]:
            out[i]=True
    return out


def distinct(start,order,owners,values):
    # Counts of unique quantities for each sorted (atom, receiving group).
    n=len(owners)
    idx=np.lexsort((values[order],owners))
    first=np.r_[True,(owners[idx][1:]!=owners[idx][:-1])|(np.diff(values[order[idx]])!=0)]
    if len(first)!=n:
        raise ValueError("Missing anchor matches")
    return np.add.reduceat(first.astype(np.int32),start)


def proposals(sp,g,atom,h):
    n=len(g)
    core,fixed,weight,old_size=anchors(g,sp,atom)
    x=np.repeat(np.arange(n,dtype=np.int32),np.diff(h.offsets))
    y=h.target
    use=(~fixed[x])&fixed[y]&(h.score>h.runner_up)
    x,y=x[use],y[use]
    val=h.score[use].astype(float)
    gap=1-h.runner_up[use]/val
    key=atom[x].astype(np.int64)*n+g[y]
    i=np.argsort(key,kind="stable")
    if not len(i):
        raise ValueError("No eligible preferences")
    ordered=key[i]
    codes,start,count=np.unique(ordered,return_index=True,return_counts=True)
    a,b=np.divmod(codes,n)
    own=g[a]==b
    def total(values):
        return np.add.reduceat(values[i],start)
    value=total(val*(1+gap))
    taxa=distinct(start,i,ordered,sp[y])
    members=distinct(start,i,ordered,x)
    mutual=total(reciprocal(sp,h,x,y))
    cross=total(sp[x]!=sp[y])
    strong=total(gap>=.15)
    # Compete against all matches, but never move toward a one-gene anchor.
    host=np.zeros(n)
    host[a[own]]=value[own]
    host_taxa=np.zeros(n,np.int32)
    host_taxa[a[own]]=taxa[own]
    eligible=~own&(weight[core[b]]>=2)&(old_size[b]+weight[a]<=300)&(cross>0)
    rank=value/np.sqrt(taxa)
    ranking=np.lexsort((b,-rank,a))
    _,top,num=np.unique(a[ranking],return_index=True,return_counts=True)
    win=ranking[top]
    rivals=np.zeros(len(top))
    rivals[num>1]=rank[ranking[top[num>1]+1]]
    tie=rank[win]==rivals
    keep=eligible[win]&~tie
    j=win[keep]
    report=dict(movable=int(np.count_nonzero(~fixed)),movable_atoms=int(len(np.unique(atom[~fixed]))),
                atoms_with_links=len(top),prefer_home=int(own[win].sum()),ties=int(tie.sum()),
                eligible_winners=len(j),moved_if_all=int(weight[a[j]].sum()))
    return dict(atom=atom,anchor=core,size=weight,old_size=old_size,gene=a[j],target=b[j],
           matches=count[j],score=value[j],mean=total(val)[j]/count[j],strong=strong[j],mutual=mutual[j],
           foreign=cross[j],home=host[a[j]],home_taxa=host_taxa[a[j]],target_species=taxa[j],
           support=members[j],gap=1-rivals[keep]/rank[j]),report


def run(name,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        d=Input(name)
        src=cache(d,"R135","phy")
        keys,g=src["keys"],src["groups"]
        atom,_=split(g,keys,np.ones(len(keys),bool))
        prior=cache(d,"R201","prior")
        h=rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
    with timed(clock,"features"):
        plan,summary=proposals(d.sp,g,atom,h)
        table(dest/"anchors.tsv",[summary])
        np.savez_compressed(dest/"plan.npz",**plan)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
