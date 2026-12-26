"""R227. Evidence-only profile library of intact R135 roots; no reference lookup."""
import sys
import os
from pathlib import Path
import multiprocessing
import numpy as np

import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.search import profile_expansion as pe
_launch_path=list(sys.path)
from common import REC,WORKING,digest,read,timed,write,task_cpus,frozen
from check_secondary import prepare
from scope import composition
from report import table
from stress_cli import validate

WEIGHT="species_henikoff_cluster"


def worker_check():
    if Path(pe.__file__).resolve().parent!=REC/"frozen01/orthohmm/search":
        raise ValueError("Wrong profile builder")
    validate()


def check_spawn():
    # Revert changes by legacy scoring helpers before starting any workers.
    sys.path[:]=_launch_path
    worker_check()
    p=multiprocessing.get_context("spawn").Process(target=worker_check)
    p.start()
    p.join()
    if p.exitcode!=0:
        raise ValueError("Worker build check failed")


def select(groups,sp):
    size,taxa,high,masks=composition(groups,sp)
    enabled=(size<=200)&(taxa>=2)
    i=np.flatnonzero(enabled[groups])
    i=i[np.argsort(groups[i],kind="stable")]
    labels,start=np.unique(groups[i],return_index=True)
    return labels,(np.split(i,start[1:]) if len(i) else []),dict(
              size=size,taxa=taxa,high=high,masks=masks)


def run(dataset,dest):
    check_spawn()
    dest.mkdir()
    clock={}
    cpu=task_cpus()
    old=REC/f"results/R135-{dataset}"
    filename=old/"phy.npz"
    sha=digest(filename)
    if sha!=read(old/"verified.json")["files"][filename.name]:
        raise ValueError("Missing or changed selection")
    with timed(clock,"read"):
        chk,db,sp,_=prepare(dataset)
        phy=frozen(dataset)/"out"/WORKING/"high_sensitivity_checkpoint"
        for name in ("gene_names.txt","gene_to_species.npy"):
            if digest(chk/name)!=digest(phy/name):
                raise ValueError("Inconsistent gene indexing")
        g=np.load(filename)["groups"]
        label,clusters,traits=select(g,sp)
    with timed(clock,"profile"):
        profiles=pe.build_cluster_profiles(clusters,db.ids,db,"BLOSUM62",cpu,
                 min_cluster_size=2,gene_to_species=sp,min_species_count=2,sequence_weighting=WEIGHT)
        ids,packed=pe._pack_profiles(profiles)
        lengths,offsets,emission,consensus,insert,trans=packed
        effective=np.array([profiles[i].effective_sequence_count for i in ids])
        del profiles
        if not np.isfinite(effective).all() or (effective<=0).any():
            raise ValueError("Invalid sequence weighting")
        roots=label[ids]
        metadata={name:values[roots] for name,values in traits.items()}
        np.savez(dest/"profiles.npz",source=roots,offset=offsets,length=lengths,seq=consensus,
                 effective=effective,transition=trans,background=pe.get_background_freqs("BLOSUM62"),
                 **metadata)
        np.save(dest/"emission.npy",emission)
    report=[]
    for tag,take in (("all",np.ones(len(ids),bool)),("single_copy",metadata["high"]==1),
                     ("more_than_two",metadata["high"]>2)):
        report.append(dict(scope=tag,eligible_all=len(clusters),profiles=int(take.sum()),
            genes=int(metadata["size"][take].sum()),columns=int(lengths[take].sum()),
            max_length=int(lengths[take].max(initial=0)),
            mean_effective=float(effective[take].mean()) if take.any() else None))
    table(dest/"counts.tsv",report)
    validate()
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,cpu=cpu,
          source=sha,weight=WEIGHT,code=digest(__file__),method=digest(pe.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


def load(dataset):
    dest=REC/f"results/R227b-{dataset}"
    meta=read(dest/"verified.json")
    if meta["weight"]!=WEIGHT or digest(__file__)!=meta["code"] or digest(pe.__file__)!=meta["method"]:
        raise ValueError("Library choices not fixed")
    for name in ("profiles.npz","emission.npy"):
        if digest(dest/name)!=meta["files"][name]:
            raise ValueError("Changed library")
    return dict(np.load(dest/"profiles.npz")),np.load(dest/"emission.npy",mmap_mode="r")


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
