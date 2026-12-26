"""R210: a direct recomputation of the locked placement rule, for every input."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import multiprocessing
import os
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import phylogeny_pipeline as pp
from numba import set_num_threads
from common import REC,PHY,WORKING,task_cpus,read,digest,timed,write
from guard_events import events
from misplaced import topology
from placement_evidence import observations
from quartets import chars,alignment_scores,quartet
from relative_divergence import residuals
from reference import Dataset,contains
from report import table
from screen_combine import cache
from stress_cli import validate


DTYPE=[("key","i8"),("speciation","?"),("called","?"),("identity","f4"),("candidate","?")]


def setup(root,names,sp,groups):
    folder=root/"out"/WORKING
    path=root/"out"/PHY
    files=sorted(f.name for f in (root/"input").iterdir())
    ids={g:i for i,g in enumerate(names)}
    species=pp._load_sequence_data(str(root/"input"),files)[1]
    tree=pp.parse_species_tree(path/"species_tree.rooted.nwk",files).tree
    depth=topology(path,species,sp,ids)
    clusters=pp._read_clusters(folder/"phylogeny_candidate_superfamilies.txt")
    families=[(f"Family{i:07d}",f) for i,f in enumerate(clusters)]
    constraints=pp._local_constraints(families,read(folder/"phylogeny_candidate_merges.json"))
    active=[i for i,(_,fam) in enumerate(families) if pp.family_requires_reconciliation(fam,species)]
    return (names,sp,groups,path,ids,species,tree,depth,families,constraints),active


def family(state,i):
    names,sp,g,path,ids,species,tree,depth,families,constraints=state
    name,genes=families[i]
    config=pp.PhylogenyConfig(mode="reconcile",root_duplication_rule="species_overlap",
            pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
    raw=(path/"gene_trees"/(name+".raw.nwk")).read_text()
    _,out=pp._choose_reconciliation(raw,name,genes,tree,{k:species[k] for k in genes},
                      config,True,False,constraints.get(name,()))
    nodes=out.reconciliation.nodes
    data=events(nodes,ids,sp,len(sp),g)
    result=np.zeros(len(data),dtype=DTYPE)
    stamp=hashlib.sha256(raw.encode()).digest()
    if not len(data):
        return result,stamp
    result["key"]=data["keys"]
    result["speciation"]=data["codes"]==1
    result["called"]=data["codes"]<=2
    genes=np.sort([ids[k] for k in genes])
    seq=chars(path,name+".faa",genes,names)
    sim=alignment_scores(seq)
    a,b=np.divmod(result["key"],len(sp))
    x,y=np.searchsorted(genes,a),np.searchsorted(genes,b)
    result["identity"]=sim[x,y]
    select=data["copies"]==1
    if np.any(select):
        obs=observations(nodes,ids,genes,sp,g,depth,sim)
        if not np.array_equal(obs["keys"],result["key"][select]):
            raise ValueError("Conflicting placement order")
        q=quartet(sim,sp[genes],x[select],y[select])
        result["candidate"][select]=obs["binary"]&obs["placed"]&(q[:,1]>.025)&(q[:,3]<=0.)
    return result,stamp


def worker(i):
    return family(STATE,i)


def proposal(data,sp,g,prior):
    if not len(data):
        return np.empty(0,np.int64)
    keys=data["key"]
    if (np.any(keys[1:]<=keys[:-1]) or not np.array_equal(contains(prior,keys),data["called"])
            or np.any(data["candidate"]&data["called"])):
        raise ValueError("Conflicting tree and native predictions")
    f=residuals(keys,sp,g,data["identity"],data["speciation"])
    return keys[data["candidate"]&f["complete"]&(f["log_excess"]<=np.log(1.25))]


def run(d,dest):
    global STATE
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"prepare"):
        g=d.groups("phy")
        STATE,active=setup(d.root,d.names,d.sp,g)
        native=cache(d,"R135","phy")["keys"]
        print(len(active),"families",flush=True)
    with timed(clock,"trees"):
        h=hashlib.sha256()
        outputs=[]
        with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=multiprocessing.get_context("fork"),
                                 initializer=set_num_threads,initargs=(1,)) as pool:
            for j,(values,sha) in enumerate(pool.map(worker,active,chunksize=24)):
                outputs.append(values)
                h.update(sha)
                if j%2500==0:
                    print(j,flush=True)
    with timed(clock,"proposal"):
        data=np.concatenate(outputs)
        data=data[np.argsort(data["key"])]
        extra=proposal(data,d.sp,g,native)
        if d.name=="qfo":
            info=cache(d,"R204b","placement")
            tree=cache(d,"R122","events")
            attr=cache(d,"R119","evidence")
            features=cache(d,"R170","features")
            mask=tree["copies"]==1
            vals=attr["values"][mask]
            selected=info["binary"]&info["placed"]&(vals[:,1]>.025)&(vals[:,3]<=0)
            selected&=features["complete"][mask]&(features["log_excess"][mask]<=np.log(1.25))
            if (not np.array_equal(info["keys"][selected],extra) or
                    not np.array_equal(data["key"],tree["keys"]) or
                    not np.array_equal(data["identity"],attr["values"][:,0])):
                raise ValueError("Not the R205b policy")
        table(dest/"counts.tsv",[dict(families=len(active),evaluated=len(data),
                 eligible=int(data["candidate"].sum()),added=len(extra),sha=hashlib.sha256(extra).hexdigest())])
        np.savez(dest/"proposal.npz",keys=extra)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
        code=digest(__file__),trees=h.hexdigest(),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
