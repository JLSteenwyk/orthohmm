"""R204: recover event topology for withheld one-overlap pairs, not all pairs."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import multiprocessing
import os
import sys

from Bio import Phylo
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import phylogeny_pipeline as pp
from numba import set_num_threads

from common import REC,WORKING,PHY,task_cpus,timed,read,digest,write
from quartets import chars,alignment_scores
from reference import Dataset
from report import table
from screen_combine import cache
from stress_cli import validate
import placement_evidence as pe


def topology(path,species,sp,ids):
    taxa={v:int(sp[ids[k]]) for k,v in species.items()}
    if len(set(taxa.values()))!=len(taxa):
        raise ValueError("Inconsistent clade indices")
    return pe.depths(Phylo.read(path/"species_tree.rooted.nwk","newick"),taxa)


def worker(i):
    (families,tree,species,path,constraints,config,d,roots,depth,hashes)=STATE
    name,genes=families[i]
    raw=(path/"gene_trees"/(name+".raw.nwk")).read_text()
    _,out=pp._choose_reconciliation(raw,name,genes,tree,{g:species[g] for g in genes},
                      config,True,False,constraints.get(name,()))
    idx=np.sort([d.ids[g] for g in genes])
    file=name+".faa"
    if digest(path/"alignments"/file)!=hashes[file]:
        raise ValueError("Alignment changed")
    aligned=chars(path,file,idx,d.names)
    sim=alignment_scores(aligned)
    data=pe.observations(out.reconciliation.nodes,d.ids,idx,d.sp,roots,depth,sim)
    return data,hashlib.sha256(raw.encode()).digest()


def run(d,dest):
    global STATE
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"prepare"):
        p=d.out/WORKING
        path=d.out/PHY
        files=sorted(f.name for f in (d.root/"input").iterdir())
        species=pp._load_sequence_data(str(d.root/"input"),files)[1]
        config=pp.PhylogenyConfig(mode="reconcile",root_duplication_rule="species_overlap",
                      pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
        tree=pp.parse_species_tree(path/"species_tree.rooted.nwk",files).tree
        depth=topology(path,species,d.sp,d.ids)
        families=[(f"Family{i:07d}",g) for i,g in enumerate(pp._read_clusters(p/"phylogeny_candidate_superfamilies.txt"))]
        constraints=pp._local_constraints(families,read(p/"phylogeny_candidate_merges.json"))
        data=cache(d,"R122","events")
        probe=data["keys"][data["copies"]==1]
        can=d.groups("candidate")
        active=np.unique(can[probe//d.n])
        hashes=REC/"results/R119-qfo/hashes.json"
        if digest(hashes)!=read(hashes.parent/"verified.json")["files"][hashes.name]:
            raise ValueError("Checksum error")
        STATE=families,tree,species,path,constraints,config,d,d.groups("phy"),depth,read(hashes)
        del can,data
        print(len(probe),len(active),flush=True)
    with timed(clock,"events"):
        trees=hashlib.sha256()
        result=[]
        # Initialize OpenMP only after forking, one alignment thread per worker.
        with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=multiprocessing.get_context("fork"),
                                 initializer=set_num_threads,initargs=(1,)) as pool:
            for i,(values,sha) in enumerate(pool.map(worker,active,chunksize=12)):
                trees.update(sha)
                result.append(values)
                if i%1000==0:
                    print("families",i,flush=True)
    with timed(clock,"verify"):
        result=np.concatenate(result)
        result.sort(order="keys")
        if not np.array_equal(result["keys"],probe):
            raise ValueError("Unexpected rooted event set")
        np.savez(dest/"placement.npz",**{k:result[k] for k in result.dtype.names})
        summary=[]
        for role in ("binary","both","placed","partial","recent","assignment"):
            mask=result[role]>0
            summary.append(dict(evidence=role,pairs=len(probe),positive=int(mask.sum()),
                              exactly_two=int((mask&(result["ncopies"]==2)).sum())))
        table(dest/"counts.tsv",summary)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          code=digest(__file__),method=digest(pe.__file__),trees=trees.hexdigest(),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
