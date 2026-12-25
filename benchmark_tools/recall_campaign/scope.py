"""R012: estimate ceilings for restricted joins, and locate concentrations of FP calls."""
import argparse
from collections import Counter
import os

import numpy as np

from common import REC, digest, write, timed
from reference import Dataset
from report import table
from screen_islands import controls


def composition(groups, sp):
    n = int(groups.max())+1
    step = int(sp.max())+1
    keys, copies = np.unique(groups.astype(np.int64)*step + sp, return_counts=True)
    blocks = keys//step
    size = np.bincount(groups)
    species = np.bincount(blocks, minlength=n)
    high = np.zeros(n, np.int32)
    np.maximum.at(high, blocks, copies)
    masks = np.zeros((n,(step+63)//64), np.uint64)
    b = (keys%step).astype(np.uint64)
    np.bitwise_or.at(masks, (blocks,b//64), np.uint64(1) << (b%64))
    return size, species, high, masks


def fp_genes(ref, fp):
    if ref.macro:
        i = list(fp)
        return ref.x[i], ref.y[i]
    if ref.name == "OrthoBench":
        pairs = [(x,y) for fi,x,y in fp]
    else:
        pairs = list(fp)
    return (np.array(p, np.int32) for p in zip(*pairs)) if pairs else ([],[])


def characterize(d, group, after, pre, outcomes, mode):
    size, species, high, mask = composition(group,d.sp)
    finalsize = np.bincount(after)
    presize = np.bincount(pre)
    stage = []
    for r, original in zip(d.refs,outcomes):
        genes = {}
        for what, (x,y) in (("FN",(r.x[r.positive & ~original.pred & r.eligible],
                                     r.y[r.positive & ~original.pred & r.eligible])),
                            ("FP",fp_genes(r,original.fp)), ("TP",(r.x[original.tp],r.y[original.tp]))):
            u, v = group[x],group[y]
            far = u != v
            silo = (mask[u]&mask[v]).sum(axis=1)==0
            if mask.shape[1] > 1:
                silo = ~np.any(mask[u]&mask[v], axis=1)
            n = np.maximum(size[u], size[v])
            l = np.minimum(size[u], size[v])
            h = np.maximum(high[u],high[v])
            q = np.maximum(species[u],species[v])
            iso = (high[u]==1)&(high[v]==1)
            sh = pre[x]==pre[y]
            z = (presize[pre[x]]==1)|(presize[pre[y]]==1)
            flags = {
              "same_candidate":~far, "different":far,"same_pre":sh,
              "same_pre_isolated":far&sh&(n==1),"same_pre_split":far&sh&(n>1),
              "disjoint":silo, "disjoint_both_unique":silo&iso,
              "disjoint_both_unique_new":silo&iso&~sh,
              "disjoint_both_unique_prior_free":silo&iso&z,
              "disjoint_isolated":silo&(n==1), "disjoint_satellite":silo&(l==1)&(n>1),
              "disjoint_both_multi":silo&(l>1), "shared_taxa":~silo&far,
              "shared_taxa_singleton":~silo&far&(l==1),
              "size_1":n==1, "size_2_10":(n>1)&(n<=10), "size_11_24":(n>10)&(n<=24),
              "size_25_59":(n>24)&(n<60), "size_60_99":(n>=60)&(n<100),
              "size_100_150":(n>=100)&(n<=150),"size_above150":n>150,
              "onecopy":h==1, "twocopy":h==2,"oligocopy":(h>2)&(h<6),
              "six_to_ten":(h>=6)&(h<=10),"overten":h>10,
              "genes_per_taxon_gt2":n>2*q, "genes_per_taxon_gt3":n>3*q,
              "final_same":after[x]==after[y], "final_large":np.maximum(finalsize[after[x]],finalsize[after[y]])>50}
            genes[what] = len(x)
            for label, cond in flags.items():
                stage.append(dict(mode=mode,endpoint=r.name,kind=what,scope=label,raw=int(cond.sum()),total=len(x)))
            if what=="FP":
                freq = sorted(Counter(u.tolist()).values(),reverse=True)
                print(mode,r.name,len(freq),"FP contributing components",freq[:5])
    return stage


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("run")
    args = parser.parse_args()
    clock={}
    dest = REC / "results" / args.run
    dest.mkdir(parents=True)
    with timed(clock,"load"):
        d = Dataset(args.dataset)
        pre,seq,can,phy,before = controls(d)
    with timed(clock,"audit"):
        rows = characterize(d,seq,seq,pre,before["seq"],"seq")
        rows += characterize(d,can,phy,pre,before["phy"],"phy")
        table(dest/"scope.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        script=digest(__file__),files={"scope.tsv":digest(dest/"scope.tsv")}))
