"""R466. Independent matched audit with ancestral duplicates and daughter expansions."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
import sys

import numpy as np

import founder_controls as cli
from lineage_review import quality
from common import HERE,REC,WORKING,digest,read,read_groups,timed,write,task_cpus
from marker_contrast import interval
from panel import rows
from partial_review import source
from report import table
from spaced_review import counts

ARMS = (("control","recovery"),("recovery","candidate"),("control","candidate"))
MODES = ("native","ancestral")
METRICS = ("precision","recall","f1")


def contrast(before,after,goal,kinds):
    parts = [quality.audit.types(group,kinds) for group in (before,after,goal)]
    for k in ("all","single","burst","ancient","between"):
        p,q,t = [v[k] for v in parts]
        gain,loss = q-p,p-q
        meta = dict(block=k,added_tp=len(gain&t),added_fp=len(gain-t),lost_tp=len(loss&t),removed_fp=len(loss-t),
                retained_tp=len(p&q&t),retained_fp=len((p&q)-t))
        if k=="between":
            if t:
                raise ValueError("Mixed history reference")
            yield dict(**meta,control_fp=len(p),fp=len(q))
            continue
        if not t:
            raise ValueError("Absent reference stratum")
        origin,result = counts(p,t),counts(q,t)
        yield dict(**meta,**{"control_"+k:v for k,v in origin.items()},**result,
                   **{"d_"+k:v-origin[k] for k,v in result.items()})


def verify(dest,item,stored):
    case = item["parent"]
    root = dest/case
    tag = cli.selected.prev.predecessor.previous.audit.tag(item)
    prepared = cli.cli.case_inputs(item,"bursts")
    _,truth,_,owners,_ = prepared
    record, = (x for x in rows(dest/"attempts.tsv") if x["case"]==case)
    outputs = {}
    for label in ("phy","control"):
        status = read(root/label/"status.json")
        receipt,out = cli.audit(root/label,"phy",status,prepared)
        if receipt!=stored[label] or status["status"]!=record["status"]:
            raise ValueError("Changed production control")
        outputs[label] = out
    cli.validate_pair(stored["phy"],stored["control"])
    if outputs["phy"] is None:
        if (root/"treatment").exists() or outputs["control"] is not None:
            raise ValueError("Projected missing case")
        return dict(**tag,status=record["status"],active=False,ancient=False),[],[]
    names = (root/"phy"/"out"/WORKING/"high_sensitivity_checkpoint"/"gene_names.txt").read_text().splitlines()
    ids = {k:i for i,k in enumerate(names)}
    order = lambda t:{tuple(sorted((ids[a],ids[b]))) for a,b in t}
    path = cli.panel.ROOT/str(item["seed"])/"histories.json"
    history = read(path)
    origin = {gene:(event["index"],*o) for event in history for gene,o in event["origins"].items()}
    kind = {g:event["kind"] for event in history for g in event["origins"]}
    goal = {pair for v in history for pair in cli.panel.independent(v["tree"])[1]}
    roots = defaultdict(list)
    for gene,(idx,_,locus,_) in origin.items():
        roots[idx,locus].append(ids[gene])
    ancestral = quality.groups_to_pairs(roots.values())
    expected = quality.groups_to_pairs([[ids[g] for g in p] for p in truth["families"].values()])
    if (len(list(cli.design.verify(history)))!=len(cli.design.DESIGN) or digest(path)!=item["history"]
            or goal!=set(map(tuple,truth["ortholog_pairs"])) or ancestral!=expected or set(owners)!=set(ids)
            or len(ids)!=len(names) or set(ids)!=set(kind)):
        raise ValueError("Unconfirmed origin or identity")
    references = dict(native=order(goal),ancestral=ancestral)
    groups = {k:list(read_groups(root/v/"out/orthohmm_orthogroups.txt",ids,named=True))
              for k,v in (("recovery","phy"),("control","control"))}
    prior = order(outputs["phy"])
    with np.load(root/"treatment"/"projection.npz") as z:
        complete,tracks = quality.validate(z,groups["recovery"],prior,record)
        extra = tracks["A"]
        new = defaultdict(list)
        for i,j in enumerate(z["final"]):
            new[int(j)].append(i)
        groups["candidate"] = list(new.values())
        tail = quality.from_encoded(z["lineage"],len(names))
        if not tail<=extra or len(tail)!=int(record["lineage"]) or tracks["B"]:
            raise ValueError("Unverified additional calls")
    labeled = [kind[x] for x in names]
    calls = dict(native=dict(control=order(outputs["control"]),recovery=prior,candidate=prior|extra),
                 ancestral={k:quality.groups_to_pairs(v) for k,v in groups.items()})
    if calls["ancestral"]["candidate"]!=complete:
        raise ValueError("Nonidentical closure")
    fragments = {k:quality.audit.fragmentation(v,list(roots.values())) for k,v in groups.items()}
    data,origins = [],[]
    for endpoint in MODES:
        t = references[endpoint]
        control,first,last = [calls[endpoint][k] for k in ("control","recovery","candidate")]
        if not first<=last:
            raise ValueError("Not an additive candidate")
        direct, = (r for r in rows(dest/"scores.tsv") if r["case"]==case and r["endpoint"]==endpoint)
        if any(abs(float(direct[k])-v)>1.e-14 for k,v in counts(last,t).items()):
            raise ValueError("Not independently reproducible")
        for a,b in ARMS:
            change = contrast(calls[endpoint][a],calls[endpoint][b],t,labeled)
            for result in change:
                data.append(dict(**tag,endpoint=endpoint,baseline=a,method=b,**result))
    channels = dict(A=extra-tail,L=tail,recovery=prior-calls["native"]["control"])
    for details in quality.classify_channels(channels,references["native"],names,origin):
        origins.append(dict(**tag,**details))
    affected = any(labeled[a]==labeled[b]=="ancient" for a,b in extra)
    card = dict(**tag,status=record["status"],active=bool(extra),ancient=affected,
                **{arm+"_"+k:v for arm,summary in fragments.items() for k,v in summary.items()})
    return card,data,origins


def shard(args):
    size,i = args
    label = f"x{size}p{i}"
    path = REC/f"results/R465-{label}"
    items,stamp = cli.inputs(size,i)
    row, = (r for r in rows(HERE/"R465_jobs.tsv") if r["dataset"]==label)
    proof = source(path,row["sha256"])
    if (proof["source"]!=stamp or proof["lock"]!=cli.selected.lock() or proof["code"]!=digest(cli.__file__)
            or len(set(proof["cores"]))!=4):
        raise ValueError("Unexpected panel")
    return label,row["sha256"],[verify(path,r,proof["proofs"][r["parent"]]) for r in items]


def summarize(attempts,data,rng):
    cells = defaultdict(list)
    for r in data:
        if r["case"] in attempts and r["block"]!="between":
            cells[tuple(r[k] for k in ("condition","endpoint","baseline","method","block"))].append(r)
    expected = {r["seed"] for r in attempts.values()}
    if len(cells)!=2*len(MODES)*len(ARMS)*4:
        raise ValueError("Missing comparisons")
    for (condition,endpoint,a,b,block),records in sorted(cells.items()):
        if len(records)!=len(expected) or {r["seed"] for r in records}!=expected:
            raise ValueError("Incomplete pairs")
        meta = dict(condition=condition,endpoint=endpoint,baseline=a,method=b,block=block,
                    pairs=len(records),**{k:sum(r[k] for r in records) for k in
                          ("added_tp","added_fp","lost_tp","removed_fp","retained_tp","retained_fp")})
        for k in METRICS:
            yield dict(**meta,metric=k,control=np.mean([r["control_"+k] for r in records]),
                       candidate=np.mean([r[k] for r in records]),**interval([r["d_"+k] for r in records],rng))


def evaluate(size,attempts,data,rng):
    by = defaultdict(list)
    for v in attempts:
        if v["taxa"]==size:
            by[v["seed"]].append(v)
    if (set(by)!=set(cli.design.SEEDS[size]) or any(len(pair)!=2 or
            {r["condition"] for r in pair}!=set(cli.panel.RATES) for pair in by.values())):
        raise ValueError("Not the designed panel")
    pairs = [pair for pair in by.values() if all(r["status"]=="complete" for r in pair)]
    eligible = {r["case"]:r for group in pairs for r in group}
    active = sum(any(v["ancient"] for v in group) for group in pairs)
    base = dict(taxa=size,attempts=2*len(by),pairs=len(pairs),active_ancient=active)
    if len(pairs)<4:
        return dict(**base,qualified=False,reason="not enough paired cases"),[]
    rows_ = [dict(taxa=size,**r) for r in summarize(eligible,data,rng)]
    wanted = [r for r in rows_ if r["baseline"]=="recovery" and r["block"] in ("all","ancient")]
    least = min(r["mean"] for r in wanted)
    earlier = min(r["mean"] for r in rows_ if r["method"]=="recovery" and
                  r["metric"]=="f1" and r["block"]=="all")
    if any(v["candidate_fragments"]>v["recovery_fragments"] for v in eligible.values()):
        raise ValueError("Unexpected fragmentation")
    positive = any(r["added_tp"] for r in wanted if r["block"]=="ancient" and r["endpoint"]=="native")
    lowest = min(r["minimum"] for r in wanted if r["metric"]=="f1" and r["block"]=="all")
    return dict(**base,qualified=active>=2 and positive and least>=0 and lowest>=-.005,
                reason="assessed",minimum_mean=least,minimum_f1=lowest,
                recovery_minimum_mean_f1=earlier,recovery_f1_guard=earlier>=-.005),rows_


def run(dest):
    proof = cli.design.ready()
    dest.mkdir()
    clock,attempts,data,origins,inputs = {},[],[],[],{}
    with timed(clock,"verify"):
        with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=multiprocessing.get_context("fork")) as pool:
            for tag,sha,cases in pool.map(shard,[(n,i) for n in cli.design.SEEDS for i in range(6)]):
                inputs[tag] = sha
                for a,b,c in cases:
                    attempts.append(a)
                    data.extend(b)
                    origins.extend(c)
                print(tag,len(attempts),flush=True)
    with timed(clock,"summarize"):
        rng = np.random.default_rng(61125)
        gates,summary = [],[]
        for size in cli.design.SEEDS:
            gate,sub = evaluate(size,attempts,data,rng)
            gates.append(gate)
            summary.extend(sub)
        for name,items in (("attempts",attempts),("strata",data),("origins",origins),
                           ("gates",gates),("intervals",summary)):
            if items:
                table(dest/(name+".tsv"),items)
    write(dest/"verified.json",dict(dataset="challenge",job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),driver=digest(cli.__file__),policy=proof,inputs=inputs,
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
