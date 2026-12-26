"""R197. One prespecified challenge comparison; no grid or retuning."""
import argparse
import os
import time

import numpy as np
import orthohmm.orthohmm as app
import leidenalg._c_leiden
from orthohmm.helpers import IndexedEdges

import sim_cli
import simulate_spaced as sim
import spaced_bridge as model
from common import HERE, REC, WORKING, digest, equivalent, labels, read, read_groups, timed, task_cpus, write
from family_space import compact, admissible
from report import table
from scope import composition
from scores import group_stats
from stress_cli import validate
from stress_spaced import ROOT, SEEDS, CHOICE


def recover_primary(root,names,sp,hits):
    """Replay the retained final graph; its edge weights are serialized as round-trip floats."""
    graph=root/"out"/WORKING/"orthohmm_edges.txt"
    ids={g:i for i,g in enumerate(names)}
    x,y,w=[],[],[]
    with graph.open() as stream:
        for line in stream:
            a,b,v=line.split()
            x.append(ids[a])
            y.append(ids[b])
            w.append(float(v))
    out=root/"replay"
    work=out/WORKING
    work.mkdir(parents=True)
    edges=IndexedEdges(names,np.array(x,np.int32),np.array(y,np.int32),np.array(w))
    if len(edges)!=read(root/"metrics.json")["counts"]["network_edges"]:
        raise ValueError("Graph changed")
    app.execute_leiden(.1,str(out),edges=edges,include_isolates=True,seed=4)
    before=app.read_index_clusters(work/"orthohmm_edges_clustered.txt",names)
    if len(np.unique(sp))!=16:
        raise ValueError("Expected the registered taxon count")
    data=([],[],[]) if len(np.unique(sp))>=app.DEFAULT_COPY_SPLIT_MIN_DATASET_SPECIES else hits
    after=app.refine_cluster_indices(before,*data,edges.sources,edges.targets,sp,rbnh_scores=edges.weights)
    return labels(before,len(names)),labels(after,len(names))


def project(root,prepared,control,threads):
    _,truth,_,owners,_=prepared
    names,sp,*hits=sim.trial.load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    sp=np.asarray(sp,np.int32)
    ids={g:i for i,g in enumerate(names)}
    n=len(ids)
    if set(ids)!=set(owners) or task_cpus()!=threads:
        raise ValueError("Universe or worker count")
    store=sim.trial.SequenceStore.from_fasta_directory(root/"input",sorted(f.name for f in (root/"input").iterdir()))
    lengths=np.empty(n,np.int32)
    for _,name,size in store.get_gene_lengths():
        lengths[ids[name]]=size
    raw,seq=recover_primary(root,names,sp,hits)
    before=labels(read_groups(root/"out/orthohmm_orthogroups.txt",ids,named=True),n)
    begin=time.monotonic(),time.process_time()
    hit,prior=sim.inputs(root,seq,sp,lengths)
    h=sim.trial.rec.evidence.leaders(sp,*prior)
    plan=sim.trial.rec.RecoveryPlan.prepare(sp,raw,seq,lengths,h,phylogenetic=False)
    combined,_=plan.recover(seq)
    g=compact(sim.trial.cores.separate_cores(combined,sp,h))
    if not equivalent(g,before):
        raise ValueError("Frozen R138 replay does not match")
    sizes,_,_,masks=composition(g,sp)
    f=model.features(sp,g,admissible(g,raw,seq,seq),masks,sizes,lengths,hit,prior)
    (use,dual),=((mask,k) for rule,mask,k in model.policies(f) if rule==CHOICE)
    new,changed,count,joins=model.assemble(f,use,dual,g,sizes,masks)
    cost=dict(replay_wall_s=time.monotonic()-begin[0],replay_cpu_s=time.process_time()-begin[1])
    # Truth is used only after committing the candidate memberships.
    projection=root/"projection.npz"
    np.savez(projection,pre=raw,primary=seq,replayed=g,trial=new)
    keys=np.array(sorted(min(ids[a],ids[b])*n+max(ids[a],ids[b]) for a,b in truth["ortholog_pairs"]),np.int64)
    old_calls=sim.trial.closure(g,sp)
    old=sim.trial.summary(old_calls,keys)
    if any(abs(control[k]-v)>1e-14 for k,v in old.items()):
        raise ValueError("Baseline counts differ")
    candidate=sim.trial.closure(new,sp)
    if len(candidate)!=len(old_calls)+count or not np.all(np.isin(old_calls,candidate)):
        raise ValueError("Unexpected change to closure")
    trial=sim.trial.summary(candidate,keys)
    return dict(experiment=CHOICE,joins=joins,added=count,predicted_pairs=len(candidate),**group_stats(new,sp),
                **trial,**{"d_"+k:v-old[k] for k,v in trial.items()},projection=digest(projection),**cost)


def preflight(dest):
    build=validate()
    sim_cli.sim.pin_cores(4)
    row=read(REC/"simulation/stress/verified.json")["datasets"][0]
    if row["seed"] in SEEDS or row["seed"]!=73261701:
        raise ValueError("Use only the first prior development case")
    prepared=sim_cli.case_inputs(row,"stress")
    control=sim_cli.run_arm(dest,"seq",prepared,build)
    projected=project(dest,prepared,control,4)
    write(dest/"verified.json",dict(dataset="pilot",job=os.environ["SLURM_JOB_ID"],
          seed=row["seed"],source=digest(__file__),primary=control,projection=projected))


def run(dest,index,sha):
    if task_cpus()!=4:
        raise ValueError("Require four physical CPUs")
    cores=sim_cli.sim.pin_cores(4)
    build=validate()
    bound=ROOT/"binding.json"
    manifest=ROOT/"verified.json"
    data=read(manifest)
    if (digest(bound)!=sha or digest(manifest)!=read(bound)["verified"] or read(bound)["choice"]!=CHOICE
            or read(bound)["source"]!=digest(HERE/"stress_spaced.py")
            or set(r["seed"] for r in data["datasets"])!=set(SEEDS) or len(data["datasets"])!=20):
        raise ValueError("Wrong challenge")
    dest.mkdir()
    write(dest/"inputs.json",dict(index=index,choice=CHOICE,binding=sha,cpus=cores,
           job=os.environ["SLURM_JOB_ID"],source=digest(__file__),driver=digest(sim.__file__),
           output=digest(sim_cli.__file__),model=digest(model.__file__),lib=digest(REC/"spaced1.so")))
    clock={}
    results=[]
    attempts=[]
    for row in data["datasets"][index::4]:
        prepared=sim_cli.case_inputs(row,ROOT.name)
        key=dict(condition=row["condition"],seed=row["seed"])
        root=dest/prepared[0]
        with timed(clock,"seq_"+prepared[0]):
            control=sim_cli.run_arm(root,"seq",prepared,build)
            attempts.append(dict(**key,**control))
        with timed(clock,"contrast_"+prepared[0]):
            results.append(dict(**key,**project(root,prepared,control,4)))
    validate()
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",results)
    write(dest/"verified.json",dict(dataset=ROOT.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
           files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("index",type=int,choices=range(4))
    p.add_argument("sha")
    p.add_argument("--id",default="R197")
    a=p.parse_args()
    if a.sha=="preflight":
        preflight(REC/f"results/{a.id}-pilot")
    else:
        run(REC/f"results/{a.id}p{a.index}-{ROOT.name}",a.index,a.sha)
