"""R122. Replay the chosen rooted trees and measure event conflicts without changing the calls."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import multiprocessing
import os
import hashlib

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import phylogeny_pipeline as pp
from common import REC,WORKING,PHY,task_cpus,read,timed,digest,write
from reference import Dataset
from screen_combine import cache


def events(nodes,ids,sp,n,root):
    children=defaultdict(list)
    info=[]
    for node in nodes:
        members=[ids[g] for g in node.genes]
        if node.parent_node_id:
            children[node.parent_node_id].append(members)
        if node.event=="leaf":
            continue
        sub=children.pop(node.node_id)
        if len(sub)<2:
            raise ValueError("Missing daughter")
        tax=[set(sp[i] for i in a) for a in sub]
        repeated=set()
        for a,b in combinations(tax,2):
            repeated.update(a&b)
        if len(repeated)!=node.species_overlap_count:
            raise ValueError("Overlap")
        code={"speciation":1,"uncertain":2,"duplication":3+(node.event_confidence=="high")}[node.pair_event]
        branch=-1. if node.branch_support is None else node.branch_support
        for first,second in combinations(sub,2):
            for i in first:
                for j in second:
                    if sp[i]==sp[j] or root[i]!=root[j]:
                        continue
                    shadow=(sp[i] in repeated)+(sp[j] in repeated)
                    info.append((min(i,j)*n+max(i,j),code,len(repeated),shadow,len(node.species),
                                min(len(first),len(second)),branch,node.mapping_conflict))
    if children:
        raise ValueError("Incomplete tree")
    return np.array(info,dtype=[("keys","i8"),("codes","i1"),("copies","i4"),("shadow","i1"),
              ("taxa","i4"),("size","i4"),("support","f4"),("mapping","?")])


def worker(i):
    families,tree,species,directory,constraints,config,ids,sp,roots=STATE
    name,genes=families[i]
    raw=(directory/f"{name}.raw.nwk").read_text()
    _,out=pp._choose_reconciliation(raw,name,genes,tree,{g:species[g] for g in genes},
                      config,True,False,constraints.get(name,()))
    data=events(out.reconciliation.nodes,ids,sp,len(ids),roots)
    return out.root_choice,hashlib.sha256(raw.encode()).digest(),data


def run(d,dest,clock):
    global STATE
    with timed(clock,"prepare"):
        p=d.out/WORKING
        path=d.out/PHY
        files=sorted(f.name for f in (d.root/"input").iterdir())
        species=pp._load_sequence_data(str(d.root/"input"),files)[1]
        config=pp.PhylogenyConfig(mode="reconcile",root_duplication_rule="species_overlap",
                      pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
        tree=pp.parse_species_tree(path/"species_tree.rooted.nwk",files).tree
        families=[(f"Family{i:07d}",g) for i,g in enumerate(pp._read_clusters(p/"phylogeny_candidate_superfamilies.txt"))]
        constraints=pp._local_constraints(families,read(p/"phylogeny_candidate_merges.json"))
        STATE=families,tree,species,path/"gene_trees",constraints,config,d.ids,d.sp,d.groups("phy")
        ambiguous=[i for i,(_,cluster) in enumerate(families) if pp.family_requires_reconciliation(cluster,species)]
        print("Reconcile",len(ambiguous),flush=True)
    with timed(clock,"events"):
        h=hashlib.sha256()
        choices=Counter()
        result=[]
        with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=multiprocessing.get_context("fork")) as pool:
            for i,(mode,sha,info) in enumerate(pool.map(worker,ambiguous,chunksize=16)):
                result.append(info)
                choices[mode]+=1
                h.update(sha)
                if i%2500==0:
                    print(i,choices,flush=True)
    with timed(clock,"verify"):
        prior=read(REC/f"results/R105b-{d.name}/audit.json")
        if h.hexdigest()!=prior["input_trees"] or choices!=prior["choices"]:
            raise ValueError("Different root choices or trees")
        data=np.concatenate(result)
        order=np.argsort(data["keys"])
        reference=cache(d,"R119","evidence")
        if (not np.array_equal(data["keys"][order],reference["keys"]) or
              not np.array_equal(data["codes"][order]<=2,reference["selected"])):
            raise ValueError("Pair or event mismatch")
        print("Matched",len(order),"changed codes",int((data["codes"][order]!=reference["codes"]).sum()))
        np.savez(dest/"events.npz",**{k:data[k][order] for k in data.dtype.names})
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
        source=digest(__file__),guard=digest(pp.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
