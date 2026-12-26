"""R119. Quantify copy conflicts for both called and uncalled within-root gene pairs."""
import argparse
import os
import numpy as np
from Bio import Phylo
from numba import set_num_threads

from common import REC,PHY,task_cpus,write,digest,timed
from reference import Dataset,contains
from screen_combine import cache
from stages import checked
from quartets import chars,quartet,alignment_scores
from orthohmm.phylogeny import canonical_species_name


def tree_distances(d):
    tree=Phylo.read(d.out/PHY/"species_tree.rooted.nwk","newick")
    species={}
    for p in (d.root/"input").iterdir():
        with p.open() as f:
            gene=next(line.split()[0][1:] for line in f if line.startswith(">"))
        species[int(d.sp[d.ids[gene]])]=canonical_species_name(p.name)
    if set(species.values())!={x.name for x in tree.get_terminals()}:
        raise ValueError("Inconsistent taxa")
    path=np.zeros((len(species),len(species)))
    for i in species:
        for j in range(i):
            path[i,j]=path[j,i]=tree.distance(species[i],species[j])
    return path


def compute(d,dest,clock):
    with timed(clock,"members"):
        path=d.out/PHY
        pairs=checked(REC/"results/R004-qfo","layers.npz","sha")
        g=d.groups("phy")
        can=d.groups("candidate")
        a,b=np.divmod(pairs["keys"],d.n)
        keep=(g[a]==g[b])&pairs["ambiguous"][can[a]]
        keys=pairs["keys"][keep]
        codes=pairs["codes"][keep]
        selected=contains(cache(d,"R083","phy")["keys"],keys)
        x,y=a[keep],b[keep]
        order=np.argsort(can[x])
        lookup=np.searchsorted(can[x][order],np.arange(can.max()+2))
        indices=np.argsort(can,kind="stable")
        start=np.searchsorted(can[indices],np.arange(can.max()+2))
        active=np.unique(can[x])
    with timed(clock,"species"):
        path_lengths=tree_distances(d)
    hashes={}
    with timed(clock,"quartets"):
        values=np.full((len(keys),7),np.nan,np.float32)
        for i,group in enumerate(active):
            ids=order[lookup[group]:lookup[group+1]]
            genes=indices[start[group]:start[group+1]]
            name=f"Family{group:07d}.faa"
            aligned=chars(path,name,genes,d.names)
            hashes[name]=digest(path/"alignments"/name)
            scores=alignment_scores(aligned)
            left=np.searchsorted(genes,x[ids])
            right=np.searchsorted(genes,y[ids])
            values[ids]=quartet(scores,d.sp[genes],left,right)
            if i%1000==0:
                print(i,len(active),flush=True)
        if not np.isfinite(values).all():
            raise ValueError("Missing alignment evidence")
    print(len(keys),int(selected.sum()))
    np.savez(dest/"evidence.npz",keys=keys,values=values,selected=selected,codes=codes,path=path_lengths)
    write(dest/"hashes.json",hashes)
    import quartets
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),quartets=digest(quartets.__file__),source="R004,R083",
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset",choices=["qfo"])
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    set_num_threads(task_cpus())
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    compute(d,dest,clock)
