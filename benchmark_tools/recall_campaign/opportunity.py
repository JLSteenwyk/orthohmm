"""R035. Decompose high-copy recall by eligibility and restoration mechanism."""
import argparse
import os

import numpy as np

from common import REC, digest, read, write, timed
from reference import contains, Dataset, packed
from scores import Outcome
from scope import fp_genes
from report import table
from score_shadow import validated


def analysis(d,dest,clock):
    with timed(clock,"preparation"):
        pre=np.load(REC/f"results/R001-{d.name}/pre_refine.npy")
        can=d.groups("candidate")
        isolated=(np.bincount(can)[can]==1)&(np.bincount(pre)[pre]>1)
        sizes=np.bincount(pre[isolated],minlength=int(pre.max())+1)
        old=validated(REC/f"results/R010-{d.name}")
        base=REC/f"results/R009-{d.name}"
        if digest(base/"edges.npz")!=read(base/"verified.json")["files"]["edges.npz"]:
            raise ValueError("RBH cache changed")
        edges=np.load(base/"edges.npz")
        mutual=np.sort(packed(edges["x"],edges["y"],d.n))
        if not np.all(isolated[old["pairs"]//d.n]):
            raise AssertionError("Overlapping")
    with timed(clock,"profile"):
        rows=[]
        bins=[2,101,151,251,501,751,1001,2001,5001,max(5002,int(sizes.max())+1)]
        for r in d.refs:
            pos=r.eligible&r.positive&isolated[r.x]&isolated[r.y]&(pre[r.x]==pre[r.y])
            k=r.keys[pos]
            gene=r.x[pos]
            m=contains(mutual,k)
            tree=contains(old["pairs"],k)
            high=contains(old["pairs"][old["high"]],k)
            free=old["family"][gene]>=0
            co=old["roots"][gene]==old["roots"][r.y[pos]]
            actual=Outcome(r,pairs=old["pairs"])
            fp,_=fp_genes(r,actual.fp)
            assert tree.sum()==actual.tp.sum()
            for lo,hi in zip(bins,bins[1:]):
                use=(sizes>=lo)&(sizes<hi)
                mask=use[pre[gene]]
                counts=np.bincount(pre[gene[mask]])
                rows.append(dict(endpoint=r.name,lo=lo,hi=hi-1,groups=int(use.sum()),
                    genes=int(sizes[use].sum()),positive=int(mask.sum()),families=int((counts>0).sum()),
                    max_positives=int(counts.max(initial=0)),rbh=int((mask&m).sum()),tried=int((mask&free).sum()),
                    root_split=int((mask&free&~co).sum()),duplication=int((mask&free&co&~tree).sum()),
                    tree_correct=int((mask&tree).sum()),tree_incorrect=int(use[pre[fp]].sum()),
                    high=int((mask&high).sum()),tree_without_rbh=int((mask&tree&~m).sum()),
                    rbh_without_tree=int((mask&~tree&m).sum())))
        table(dest/"scope.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
                                   code=digest(__file__),files={"scope.tsv":digest(dest/"scope.tsv")}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset("qfo")
    analysis(d,dest,clock)
