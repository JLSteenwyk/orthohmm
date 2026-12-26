"""R467. Separate direct and induced errors after the R461 transfer rejection."""
from collections import Counter
import os
import sys

import numpy as np
import challenge_errors as prior
from common import ARCHIVE, REC, WORKING, digest, read, timed, write
from panel import rows
from report import table

yeast = prior.yeast


def closure(original, final, extra, lineage, names, sp):
    n = len(names)
    if (not n or len(set(names))!=n or len(original)!=n or len(final)!=n or
        len(sp)!=n or not set(lineage)<=set(extra) or
        any(np.any(np.diff(keys)<=0) for keys in (extra,lineage))):
        raise ValueError("Bad projection")
    parent = {}
    def root(k):
        while k in parent:
            k = parent[k]
        return k

    for channel,keys in (("A",np.setdiff1d(extra,lineage)),("L",lineage)):
        direct = set()
        for i,j in zip(*np.divmod(keys,n)):
            if not 0<=i<j<n or sp[i]==sp[j] or final[i]!=final[j]:
                raise ValueError("Invalid ortholog")
            direct.add(tuple(sorted((names[i],names[j]))))
            u,v = root(original[i]),root(original[j])
            if u!=v:
                parent[v] = u
        after = yeast.groups(names,[root(i) for i in original])
        if channel=="L" and (set(map(frozenset,after.values()))!=
                              set(map(frozenset,yeast.groups(names,final).values()))):
            raise ValueError("Original and final groups not linked by accepted calls")
        yield channel,after,direct


def inspect(folder):
    before = yeast.inputs(yeast.ROOT)
    if before["dataset"]!="ygob" or before["mode"]!="phy":
        raise ValueError("Wrong controls")
    cp = yeast.ROOT/"out"/WORKING/"high_sensitivity_checkpoint"
    names = (cp/"gene_names.txt").read_text().splitlines()
    sp = np.load(cp/"gene_to_species.npy")
    species = dict(zip(names,sp,strict=True))
    _,_,_,_,pillars,universe = yeast.yc.ygob.preflight(ARCHIVE)
    known = yeast.yc.membership(pillars)
    if set(names)!=universe:
        raise ValueError("Incompatible proteomes")
    with np.load(folder/"prediction/projection.npz") as data:
        g,h,a,l = (data[k] for k in ("original","final","extra","lineage"))
    groups = yeast.groups(names,g)
    if (set(map(frozenset,groups.values()))!=
        set(map(frozenset,yeast.yc.groups(yeast.ROOT,"phy").values()))):
        raise ValueError("Changed initial groups")
    old = yeast.yc.projected(groups,known)
    truth = yeast.yc.projected(pillars,universe)
    initial = old
    results = []
    for step,out,direct in closure(g,h,a,l,names,sp):
        new = yeast.yc.projected(out,known)
        counts = prior.partition(old,new,direct,known,species)
        for kind in ("direct","indirect_cross","indirect_same"):
            tp,fp = (counts.get(kind,Counter())[k] for k in ("tp","fp"))
            results.append(dict(channel=step,kind=kind,tp=tp,fp=fp,total=tp+fp,
                                marginal_precision=tp/(tp+fp) if tp+fp else None))
        old = new
    delta = yeast.yc.change(truth,initial,old)
    row, = (v for v in rows(folder/"scores.tsv") if v["experiment"]=="challenger")
    for k in ("tp","fp"):
        if not sum(v[k] for v in results)==delta["added_"+k]==int(row["added_"+k]):
            raise ValueError("Counts differ")
    return results


def run(dest):
    folder,receipt = prior.bound("R461","ygob")
    if not any(v["baseline"]=="recovery" and v["metric"]=="precision" and float(v["high"])<0
               for v in rows(folder/"contrast.tsv")):
        raise ValueError("Only for rejected transfer")
    dest.mkdir()
    clock = {}
    with timed(clock,"accounting"):
        table(dest/"errors.tsv",inspect(folder))
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parent=receipt,files={"errors.tsv":digest(dest/"errors.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
