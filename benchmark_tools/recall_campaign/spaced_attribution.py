"""R199c: post-hoc error accounting for a single failed YGOB transfer check."""
import os
import sys
from collections import Counter,defaultdict
from itertools import product

import numpy as np

from common import ARCHIVE, REC, WORKING, digest, write, read, timed
from panel import rows
from report import table
from ygob_confirmation import membership,ygob
from ygob_attribution import concentration


def audit(dest):
    clock={}
    dest.mkdir()
    with timed(clock,"bind"):
        previous=REC/"results/R199b-ygob"
        for k,v in read(previous/"verified.json")["files"].items():
            if digest(previous/k)!=v:
                raise ValueError("Altered transfer")
        a,b=[np.load(REC/f"results/{code}-ygob/projection.npz") for code in ("R199","R199b")]
        if set(a.files)!=set(b.files) or any(not np.array_equal(a[k],b[k]) for k in a.files):
            raise ValueError("Scorer retry altered predictions")
        folder=REC/"confirmation/R141-ygob-seq/out"/WORKING/"high_sensitivity_checkpoint"
        names=(folder/"gene_names.txt").read_text().splitlines()
        sp=np.load(folder/"gene_to_species.npy")
        _,_,_,_,pillars,universe=ygob.preflight(ARCHIVE)
        if set(names)!=universe:
            raise ValueError("Different proteomes")
        known=membership(pillars)
    with timed(clock,"assess"):
        members=defaultdict(lambda:defaultdict(list))
        for i,(before,after) in enumerate(zip(b["groups"],b["proposed"])):
            members[after][before].append(i)
        parents=defaultdict(Counter)
        joined=0
        for k,f in members.items():
            if len(f)==1:
                continue
            x,y=f.values()
            if not set(sp[x]).isdisjoint(sp[y]):
                raise ValueError("Taxon conflict")
            joined+=1
            channel="multi" if len(set(sp[x]))!=len(x) or len(set(sp[y]))!=len(y) else "single"
            for u,v in product(x,y):
                if names[u] in known and names[v] in known:
                    correct=known[names[u]]==known[names[v]]
                    parents[channel,k]["tp" if correct else "fp"]+=1
        stats=list(concentration(parents))
        expected,=rows(previous/"scores.tsv")
        if (joined!=int(expected["joins"]) or any(stats[0][k]!=int(expected["added_"+k]) for k in ("tp","fp"))):
            raise ValueError("Mismatch in change attribution")
        table(dest/"concentration.tsv",stats)
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    audit(REC/"results"/sys.argv[1])
