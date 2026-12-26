"""R105. Audit the application root guard and cross-candidate pair projection."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import hashlib
import multiprocessing
import os
from dataclasses import replace
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import phylogeny_pipeline as pp, family_recovery as rec
from orthohmm.recovery_output import PhylogenyRecovery
from common import REC,WORKING,PHY,task_cpus,read,write,timed,digest,labels,equivalent
from reference import Dataset
from screen_bridge import get_hits
from screen_combine import cache
from screen_sparse import read_extra


def worker(i):
    families,tree,species,directory,constraints,config=STATE
    name,genes=families[i]
    raw=(directory/f"{name}.raw.nwk").read_text()
    _,out=pp._choose_reconciliation(raw,name,genes,tree,{g:species[g] for g in genes},
                      config,True,False,constraints.get(name,()))
    return replace(out,reconciliation=None),hashlib.sha256(raw.encode()).digest()


def run(d,dest,clock,expected="R083"):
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
        records=read(p/"phylogeny_candidate_merges.json")
        constraints=pp._local_constraints(families,records)
        STATE=families,tree,species,path/"gene_trees",constraints,config
        ambiguous=[i for i,(_,cluster) in enumerate(families) if pp.family_requires_reconciliation(cluster,species)]
        print("Reconcile",len(ambiguous),flush=True)
    with timed(clock,"guard"):
        resolved={}
        h=hashlib.sha256()
        choices=Counter()
        with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=multiprocessing.get_context("fork")) as pool:
            for i,(out,sha) in enumerate(pool.map(worker,ambiguous,chunksize=16)):
                resolved[out.family_id]=out
                choices[out.root_choice]+=1
                h.update(sha)
                if i%5000==0:
                    print(i,choices,flush=True)
        print(h.hexdigest(),choices)
    with timed(clock,"projection"):
        outcomes=[resolved[name] if name in resolved else pp._bypass_family(name,g,species) for name,g in families]
        if records:
            outcomes,changes=pp.apply_satellite_membership_constraints(outcomes,records)
            print("Membership",changes,flush=True)
        before=labels(([d.ids[g] for g in members] for out in outcomes for members in out.root_groups),d.n)
        if not equivalent(d.groups("phy"),before):
            raise ValueError("Changed protected partition")
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        pre=np.load(REC/f"results/R001-{d.name}/pre_refine.npy")
        extra=read_extra(d,"R053")
        plan=rec.RecoveryPlan.prepare(d.sp,pre,d.groups("candidate"),lengths,
              rec.evidence.leaders(d.sp,get_hits(d),tuple(extra[k] for k in ("x","y","score"))),phylogenetic=True)
        result=PhylogenyRecovery(plan,d.ids).project(outcomes)
    with timed(clock,"verify"):
        candidate=cache(d,expected,"phy")
        g=labels(([d.ids[x] for x in part] for _,part in result.roots),d.n)
        if not equivalent(g,candidate["groups"]):
            raise ValueError("Changed final partition")
        def pairs():
            for outcome in outcomes:
                yield from outcome.ortholog_pairs
            for a,b,c in result.added_pairs:
                yield a,b
        def code(i,j):
            return min(i,j)*d.n+max(i,j)
        keys=np.fromiter((code(d.ids[a],d.ids[b]) for a,b in pairs()),np.int64)
        keys.sort()
        if not np.array_equal(keys,candidate["keys"]):
            raise ValueError(("Different pair set",len(keys),len(candidate["keys"]),
                             len(np.setxor1d(keys,candidate["keys"]))))
        print("matched",len(result.roots),len(keys),len(result.added_pairs))
        write(dest/"audit.json",dict(groups=len(result.roots),pairs=len(keys),extra=len(result.added_pairs),
             evidence=dict(Counter(result.events.values())),choices=dict(choices),
             input_trees=h.hexdigest(),pair_sha=hashlib.sha256(keys).hexdigest()))
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
        source=digest(__file__),expected=expected,guard=digest(pp.__file__),app=digest(rec.__file__),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--expected",default="R083")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.expected)
