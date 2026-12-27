"""R926. Calculate necessary donor trees, then compare with the unfiltered deployment."""
import os
import sys
from types import SimpleNamespace

import numpy as np

import ancestral_bridges as bridges
import bridge_read as source
from common import HERE,REC,WORKING,PHY,digest,labels,read_groups,frozen,read,task_cpus,timed,write
from exchange_qfo import design
from family_exchange import Product,fracture,fingerprint
import guide_work as alg
from panel import rows
from report import table
from validation_register import records


def inventory():
    response = source.response
    a = response.runner
    _, pp, files, manifest = a.setup()
    base = frozen("qfo")
    path = base/"out"/WORKING/"high_sensitivity_checkpoint"
    raw = path/"gene_names.txt"
    ids = {v:k for k,v in enumerate(raw.read_text().splitlines())}
    sp = np.load(path/"gene_to_species.npy")
    trace = source.evidence.artifact("R003","qfo","trace.npz")
    sha = read(trace.parent/"verified.json")["checkpoint"]
    primary = source.checkpoint(path,sha)
    seq, _ = pp._load_sequence_data(str(base/"input"),files)
    if (not ids.keys()==seq.keys() or len(sp)!=len(ids) or
            manifest["inputs"]!={k:digest(base/"input"/k) for k in files}):
        raise ValueError("Different input sequences")
    numbers = np.array([len(seq[k]) for k in ids])
    d = SimpleNamespace(name="qfo",ids=ids,n=len(ids),sp=sp)
    raw = source.demand.checked("R789")
    def assignment(policy):
        ref, = records("R795_plans",policy=policy)
        target = raw/policy/WORKING/source.demand.original.CANDIDATES
        if digest(target)!=ref["partition"]:
            raise ValueError("Candidate input mismatch")
        return labels(read_groups(target,ids),d.n)
    candidate,donor = map(assignment,("observed","no_large"))
    group,pairs,stamp = response.read_phy(d,"R812","observed",a.__file__)
    r, = records("R812_jobs")
    if (r["sha256"]!=stamp or response.protocol.reference()["full"]!=(len(pairs),response.signature(pairs))):
        raise ValueError("Different A predictions")
    anchor = Product(candidate,group,pairs)
    seed_source = frozen("qfo","seq")/"out"/WORKING/source.demand.original.CLUSTERS
    seeds = labels(read_groups(seed_source,ids),d.n)
    return d,anchor,donor,primary,numbers,seeds,sha


def validate_work(data):
    values = {r["stage"]:r for r in data}
    for policy,kind,key in (("observed","all","anchor"),("no_large","all","donor"),
                            ("no_large","new","archival")):
        archived, = records("R795_sizes",policy=policy,kind=kind)
        for field,k in (("trees","n"),("oversize","above234"),("oversize_residues","above234_aa"),
                        *((s,s) for s in ("genes","residues","largest","longest","possible_pairs"))):
            if values[key][field]!=int(archived[k]):
                raise ValueError(("Tree workload changed",policy,kind,k,archived[k],values[key][field]))
    logged, = records("R798_trees")
    target, = records("R795_plans",policy="no_large")
    if (values["archival"]["trees"]!=int(logged["aligned"]) or
            values["additional"]["trees"]!=int(logged["aligned"])+int(target["from_unexpanded"])):
        raise ValueError("Unaccounted reuse")


def donor_data(d, candidate, sha):
    target = source.demand.checked("R822")
    record, = records("R822_guides")
    stamp, = records("R812_response")
    audit = source.demand.checked("R922")
    prior = read(audit/"verified.json")
    groups,pairs,digest_b = source.response.read_phy(d,"R822","no_large",source.copy_guides.__file__)
    if (prior["routing"]!=digest(bridges.__file__) or prior["protocol"]!=bridges.LOCK
            or prior["inputs"]["primary"]!=sha or prior["inputs"]["R822"]!=digest_b
            or digest(target/"out"/PHY/source.response.runner.tree.FILES[0])!=stamp["guide"]
            or stamp["guide"]!=record["result_guide"]):
        raise ValueError("Different guide or prior rule")
    return Product(candidate,groups,pairs),target/"out"/PHY/source.response.runner.tree.FILES[3]


def confirm_core(a,b,d,hits,nodes,core):
    """Retain all A predictions but expose only the surviving donor trees."""
    inside = core[b.pairs//d.n] & core[b.pairs%d.n]
    def subset(v):
        keep = np.where(core,v,np.arange(d.n)+d.n)
        return np.unique(keep,return_inverse=True)[1].reshape(-1)
    filtered = Product(subset(b.candidate),subset(b.groups),b.pairs[inside])
    stream = (r for r in rows(nodes) if core[d.ids[r["genes"].split(",",1)[0]]])
    label,add,stats = next(item for item in bridges.build(stream,d.ids,a,filtered,d.sp,hits)
                           if item[0]==bridges.PRIMARY)
    state = bridges.combine(a,filtered,add,d.sp)
    row, = records("R922_audit",rule=label)
    if (int(row["added"])!=len(add) or row["pair_hash"]!=source.response.signature(state.pairs)
            or row["membership"]!=fingerprint(state.groups)):
        raise ValueError("Core changed the primary R921 result")
    return dict(bridge_trees=stats.get("trees",0),bridge_added=len(add),bridge_membership=row["membership"],
                bridge_pairs=row["pair_hash"])


def run(name):
    if (task_cpus()!=1 or name.split("-")[1]!="qfo" or digest(HERE/"SINGLE_GUIDE_COST.md")!=alg.LOCK):
        raise ValueError("Wrong protocol")
    dest=REC/"results"/name
    dest.mkdir()
    pins = source.validate_build()
    clock = {}
    with timed(clock,"prior"):
        d,a,candidate,hits,lengths,seeds,sha = inventory()
        plan = alg.prior(a,candidate,d.sp)
        core,edges = alg.before_bridges(a,candidate,d.sp,hits,plan.fresh)
        fresh = plan.fresh & (fracture(candidate,seeds)|fracture(seeds,candidate))
        work = list(alg.workloads(a,candidate,d.sp,lengths,plan,(("archival",fresh),("bridge",core))))
        validate_work(work)
        table(dest/"work.tsv",work)
    with timed(clock,"verify"):
        b,nodes = donor_data(d,candidate,sha)
        proof = confirm_core(a,b,d,hits,nodes,core)
        if proof["bridge_trees"]!=work[-1]["trees"]:
            raise ValueError("Core census")
        groups,calls,meta = alg.execute(a,b,d.sp,plan)
        current,prior = design(groups,calls,d.sp),design(a.groups,a.pairs,d.sp)
        audit = dict(**meta,**edges,**proof,**current,**{"old_"+k:v for k,v in prior.items()})
    with timed(clock,"assess"):
        view = source.response.dataset("qfo")
        if d.ids!=view.ids or not np.array_equal(d.sp,view.sp):
            raise ValueError("Different label projection")
        scores,units = [],[]
        state = Product(a.candidate,groups,calls)
        for r in view.refs:
            detail,families = source.assess(r,a,state,len(calls)-len(a.pairs))
            scores.append(dict(endpoint=r.name,**detail))
            units.extend(dict(endpoint=r.name,**row) for row in families)
    table(dest/"audit.tsv",[audit])
    table(dest/"scores.tsv",scores)
    table(dest/"units.tsv",units)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],clock=clock,pins=pins,
          code=digest(__file__),routing=digest(alg.__file__),reader=digest(source.__file__),lock=alg.LOCK,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
