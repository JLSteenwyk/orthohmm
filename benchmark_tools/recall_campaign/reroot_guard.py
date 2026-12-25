"""R033b: defined fallback for unresolved stars in the experimental rooting arm."""
import argparse
import os
import reroot
from common import REC, digest, timed, verify, write, read
from orthohmm.phylogeny import PhylogenyConfigurationError
from reference import Dataset


original=reroot.trial


def guarded(name,raw,genes,species,tree,alt,constraints,root):
    try:
        result=original(name,raw,genes,species,tree,alt,constraints,root)
    except PhylogenyConfigurationError as exc:
        if root!="min_variance" or str(exc)!="Tree has no eligible edge on which to root.":
            raise
        print("control_for_unresolved",name,flush=True)
        return original(name,raw,genes,species,tree,alt,constraints,"control")
    leaves=sorted(g for block in result.root_groups for g in block)
    if leaves!=sorted(genes):
        if root!="midpoint":
            raise ValueError("Unexpected loss during rooting: "+root+" "+name)
        print("control_for_missing_leaf",name,flush=True)
        return original(name,raw,genes,species,tree,alt,constraints,"control")
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("dataset")
    parser.add_argument("run")
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    verify()
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    reroot.trial=guarded
    reroot.run(d,dest,clock,0)
    write(dest/"guard.json",dict(guard=digest(__file__),receipt=digest(dest/"verified.json"),
        code=digest(reroot.__file__),job=os.environ["SLURM_JOB_ID"]))
