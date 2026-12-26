"""R206: inputs from the inferred tree/graph only, no annotated reference data."""
import os
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.recovery_evidence import Leaders
from common import REC,WORKING,PHY,frozen,read,write,digest,timed,read_groups,labels
from reference import contains
from report import table
from screen_graft import mapping
from screen_combine import cache
from stress_cli import validate
import teacher_evidence as model


class Input:
    def __init__(self,dataset):
        self.name=dataset
        self.root=frozen(dataset)
        self.out=self.root/"out"
        cp=self.out/WORKING/"high_sensitivity_checkpoint"
        self.sp=np.load(cp/"gene_to_species.npy")
        self.ids={k:i for i,k in enumerate((cp/"gene_names.txt").read_text().splitlines())}
        self.n=len(self.sp)
        if len(self.ids)!=self.n:
            raise ValueError("Non-unique labels")
        fn=self.out/WORKING/"phylogeny_candidate_superfamilies.txt"
        self.can=labels(read_groups(fn,self.ids,named=False),self.n)
        folder=REC/f"results/R001-{dataset}"
        if read(folder/"replay.json")["files"]["pre_refine.npy"]!=digest(folder/"pre_refine.npy"):
            raise ValueError("Changed parents")
        self.pre=np.load(folder/"pre_refine.npy")


def run(dataset,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        d=Input(dataset)
        lca=mapping(d)
        prior=cache(d,"R201","prior")
        h=Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        native=cache(d,"R135","phy")
        trace=REC/f"results/R003-{d.name}/trace.npz"
        if digest(trace)!=read(trace.parent/"verified.json")["trace"]:
            raise ValueError("Lengths changed")
        lengths=np.load(trace)["lengths"]
        teacher,free=model.domains(d.pre,d.can,d.sp)
        keys=model.pairs(d.pre,d.can,d.sp,teacher,free,h)
        x,y=np.divmod(keys,d.n)
        train=teacher[x]
        if (not np.array_equal(teacher[y],train) or not np.array_equal(free[x]&free[y],~train)
                or np.any(d.pre[x]!=d.pre[y]) or set(d.pre[x[train]])&set(d.pre[x[~train]])):
            raise ValueError("Target and teacher not disjoint")
        print("pairs",int(train.sum()),int((~train).sum()),flush=True)
        print("families",len(np.unique(d.pre[x[train]])),len(np.unique(d.pre[x[~train]])),flush=True)
    counts=[]
    with timed(clock,"extract"):
        for arm,selection in (("teacher",train),("target",~train)):
            k=keys[selection]
            a,b=x[selection],y[selection]
            attributes=model.describe(k,d.sp,h,lengths,lca)
            if not np.isfinite(attributes).all():
                raise ValueError("Invalid training features")
            items=dict(pairs=k,features=attributes,parents=d.pre[a])
            if arm=="teacher":
                items["labels"]=contains(native["keys"],k)
            else:
                items["prior"]=native["groups"][a]==native["groups"][b]
                if not np.array_equal(items["prior"],contains(native["keys"],k)):
                    raise ValueError("Sequence and pair closure differ for isolated copies")
            counts.append(dict(arm=arm,pairs=len(k),parents=len(np.unique(d.pre[a])),
                          genes=len(np.unique(np.r_[a,b])),native=int(contains(native["keys"],k).sum()),
                          reciprocal=int(attributes[:,0].sum())))
            np.savez(dest/(arm+".npz"),**items)
    table(dest/"counts.tsv",counts)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
             source=digest(__file__),features=digest(model.__file__),names=model.NAMES,
             tree=digest(d.out/PHY/"species_tree.rooted.nwk"),
             files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
