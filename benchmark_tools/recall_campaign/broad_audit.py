"""R706: re-read all R704/705 results and project them onto matched nested labels."""
from collections import Counter,defaultdict
from itertools import product
import os
import sys

import numpy as np
import broad_cli as launch
from broad_cli import design,cli,peer
from common import PHY,REC,WORKING,digest,read,task_cpus,timed,write
import evidence_channels as signals
import founder_trace as founders
import order_review as review
from panel import rows
from partial_review import source
from report import table
import sim_compare_audit as compare


LABELS = ("full","shared48")
ARMS = ("control","recovery","of")
METRICS = ("tp","fp","fn","tn","calls","precision","recall","f1","fpr","fnr","coverage")
STRUCTURE = ("groups","singletons","singleton_fraction","n_families","empty_founders","fragmented","merged")


def verified(i,stamp,gen,other):
    prefix = "R705" if other else "R704"
    folder = REC/f"results/{prefix}-p{i}"
    proof = source(folder)
    attempts = list(rows(folder/"attempts.tsv"))
    if (proof["protocol"]!=stamp or proof["source"]!=gen or proof["script"]!=digest(launch.__file__)
            or proof["dataset"]!=f"p{i}" or len(set(proof["cores"]))!=4 or len(attempts)!=(8 if other else 16)):
        raise ValueError("Incomplete experiment")
    return folder,proof,attempts


def orthofinder(folder,item,mode,tool,attempt):
    record = launch.record(item,mode,folder.name)
    prepared,expected = peer.materialize(record,item)
    case = prepared[0]
    dest = folder/(case+"-"+mode)
    receipt = compare.prior(dest,attempt["receipt"])
    exe,info,observed = peer.tools(dest)
    if (observed!=tool or receipt["case"]!=case or receipt["status"]!=0 or
            receipt["mode"]!=mode or receipt["inputs"]!=record["input_digest"] or
            receipt["truth"]!=record["truth"] or read(dest/"command.json")!=dict(
                case=case,cmd=peer.command(dest,mode,exe),tool=tool,inputs=expected,env=info["environment"])):
        raise ValueError("Different OF command or version")
    peer.of.check_files(dest,expected,info)
    native = peer.of.tools.validate(dest,"of-"+mode)
    if native!=read(dest/"validation.json"):
        raise ValueError("Different OF readback")
    stats,calls,truth = compare.relations(dest,mode,prepared,native)
    groups_file, = (dest/"out").glob("Results_*/Orthogroups/Orthogroups.txt")
    groups = compare.read_groups(groups_file,True)
    return stats,calls,groups,"complete",dest


def orthohmm(folder,prepared,mode,arm,receipt,attempt):
    case = prepared[0]
    key = arm+"_"+mode
    root = folder/case/key
    status = read(root/"status.json")
    proof,calls = cli.cli.audit(root,mode,status,prepared)
    if proof!=receipt["proofs"][case][key] or attempt["sha"]!=digest(root/"status.json"):
        raise ValueError("Invalid OrthoHMM2 replay")
    if calls is None:
        return status,None,None,status["status"],root
    observed = review.pairs(root,mode,prepared[3])
    if calls!=observed or status["predicted_pairs"]!=len(observed):
        raise ValueError("Prediction set differs")
    groups = compare.read_groups(root/"out/orthohmm_orthogroups.txt",True)
    return status,calls,groups,"complete",root


def project(case,anchor):
    full = case[1]
    genes = case[3]
    targets = set(map(tuple,full["ortholog_pairs"]))
    common = set(map(tuple,anchor[1]["ortholog_pairs"]))
    if not anchor[3].items()<=genes.items() or review.restrict(targets,anchor[3])!=common:
        raise ValueError("Invalid anchor truth")
    return {"full":(targets,genes,list(full["families"].values())),
            "shared48":(common,anchor[3],list(anchor[1]["families"].values()))}


def trim(groups,owners):
    result = [[g for g in group if g in owners] for group in groups]
    return [r for r in result if r]


def observe(tag,ref,calls,groups):
    truth,owners,families = ref
    result = dict(**tag,genes=len(owners),positives=len(truth))
    if calls is None:
        result.update({k:None for k in (*METRICS,*STRUCTURE)})
        return dict(**result,pair_digest=None,attempt_recall=0.,attempt_f1=0.)
    allowed = review.restrict(calls,owners)
    scores = review.counts(allowed,truth,owners)
    result.update(scores)
    result.update(compare.structure(trim(groups,owners),families,owners))
    return dict(**result,pair_digest=peer.compact_hash(sorted(allowed)),attempt_recall=scores["recall"],
                attempt_f1=scores["f1"])


def classify(roots,raw,refs,seed,n):
    owners = refs["full"][1]
    names = (roots[0]/"out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
    ids = {g:i for i,g in enumerate(names)}
    if owners.keys()!=ids.keys() or len(ids)!=len(names):
        raise ValueError("Changed identifiers")
    def encode(pairs):
        return np.array(sorted(min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b])
                               for a,b in pairs),dtype=np.int64)
    data = [signals.catalog(root,ids,owners,i==1) for i,root in enumerate(roots)]
    for pairs,catalog in zip(raw,data,strict=True):
        if not np.array_equal(encode(pairs),catalog[0]):
            raise ValueError("Evidence does not match prediction")
    keys,code = signals.pair_table(*data,roots[0],len(ids))
    history = read(design.ROOT/str(seed)/"histories.json")
    origins = {gene:(h["index"],*event) for h in history for gene,event in h["origins"].items() if gene in owners}
    old,new = [founders.decode(rows(root/"out"/PHY/"orthohmm_root_hogs.tsv"),owners) for root in roots]
    mapping = signals.joined(rows(roots[1]/"out"/PHY/signals.JOINS),owners,
                      read(roots[1]/"out"/PHY/"provenance_manifest.json")["family_recovery"])
    if (origins.keys()!=owners.keys() or {g for g in old if old[g]!=new[g]}!=mapping.keys() or
        any((new[g],old[g])!=mapping[g][:2] for g in mapping)):
        raise ValueError("Moved without a matching source")
    events = {fam:signals.TIERS[c] for fam,_,c in mapping.values()}
    support,changes = [],[]
    for scope,(goal,genes,_) in refs.items():
        keep = np.array([g in genes for g in names],dtype=bool)
        eligible = keep[keys//len(ids)] & keep[keys%len(ids)]
        correct = signals.contains(encode(goal),keys[eligible])
        tag = dict(taxa=n,seed=seed,scope=scope)
        coded = list(signals.annotate(tag,code[eligible],correct,~correct))
        support.extend(coded)
        # Count source impurity against the entire input, even if its
        # contaminating member is outside the common scoring set.
        calls = [review.restrict(v,genes) for v in raw]
        details = founders.explain(calls,goal,old,new,events,origins,history)
        expected,observed = Counter(),Counter()
        for r in coded:
            if "none" not in (r["before"],r["after"]):
                continue
            event = "added" if r["before"]=="none" else "removed"
            channel = r["after"] if r["after"].startswith("hmm_") else "same_source"
            for k in ("tp","fp"):
                expected[event,channel,k] += r[k]
        for (event,channel,stem,relation,mixed),counts in sorted(details.items()):
            changes.append(dict(**tag,event=event,channel=channel,stem=stem,relation=relation,
                                mixed=mixed,tp=counts["tp"],fp=counts["fp"]))
            for k in ("tp","fp"):
                observed[event,channel,k] += counts[k]
        if expected!=observed:
            raise ValueError("Event and evidence readbacks differ")
    return support,changes


def difference(tag,truth,a,b):
    counts = review.delta(a,b,truth)
    if (len(a)!=sum(counts[k] for k in ("retained_tp","retained_fp","lost_tp","removed_fp")) or
        len(b)!=sum(counts[k] for k in ("retained_tp","retained_fp","added_tp","added_fp"))):
        raise ValueError("Nonconserving changes")
    return dict(**tag,**counts)


def contrasts(calls,refs,seed):
    for n,scope,mode in product(design.SIZES,LABELS,cli.MODES):
        truth = refs[n][scope][0]
        tag = dict(seed=seed,taxa=n,scope=scope,mode=mode)
        b = calls[n,scope,mode,"recovery"]
        for arm in ("control","of"):
            a = calls[n,scope,mode,arm]
            if a is not None and b is not None:
                yield difference(dict(**tag,contrast="vs_"+arm),truth,a,b)
        if scope!="shared48" or n==48:
            continue
        for arm in ARMS:
            a,b = [calls[k,scope,mode,arm] for k in (n-1,n)]
            if a is not None and b is not None:
                yield difference(dict(**tag,contrast="step_"+arm),truth,a,b)


def audit(i,stamp):
    seed = design.SEEDS[i]
    cases,plans,tool,parent = launch.inputs(i,stamp)
    clusters = [verified(i,stamp,parent,flag) for flag in (False,True)]
    anchor = peer.sim.case_inputs(cases[48],"broad")
    scores,support,changes = [],[],[]
    refs,stored = {},{}
    for j,n in enumerate(design.order(i)):
        item = cases[n]
        prepared = peer.sim.case_inputs(item,"broad")
        refs[n] = project(prepared,anchor)
        roots = {}
        for other,(folder,proof,attempts) in enumerate(clusters):
            schedule = launch.schedule(plans,i,j,n,bool(other))
            hit_data = None
            for k,(mode,arm) in enumerate(schedule):
                a = attempts[j*len(schedule)+k]
                if (a["case"]!=item["parent"] or a["mode"]!=mode or a["arm"]!=arm or
                        int(a["taxa"])!=n or int(a["seed"])!=seed):
                    raise ValueError("Incorrect arm")
                if other:
                    result = orthofinder(folder,item,mode,tool,a)
                else:
                    result = orthohmm(folder,prepared,mode,arm,proof,a)
                    hits = proof["proofs"][item["parent"]][arm+"_"+mode]["hits"]
                    if hit_data is not None and hits!=hit_data:
                        raise ValueError("Search check failed")
                    hit_data = hits
                    if mode=="phy":
                        roots[arm] = result[-1]
                stats,calls,groups,status,_ = result
                for scope,ref in refs[n].items():
                    tag = dict(taxa=n,seed=seed,scope=scope,mode=mode,arm=arm,status=status)
                    score = observe(tag,ref,calls,groups)
                    if scope=="full" and calls is not None:
                        if any(score[key]!=stats[key] for key in (*review.MEASURES,"tp","fp","fn")):
                            raise ValueError("Full input score mismatch")
                    scores.append(score)
                    stored[n,scope,mode,arm] = None if calls is None else review.restrict(calls,ref[1])
        native = [stored[n,"full","phy",a] for a in cli.ARMS]
        if any(c is None for c in native):
            if not all(c is None for c in native):
                raise ValueError("Inconsistent eligibility")
        else:
            tiers,events = classify([roots[a] for a in cli.ARMS],native,refs[n],seed,n)
            support.extend(tiers)
            changes.extend(events)
    if len(scores)!=48:
        raise ValueError("Missing score rows")
    payload = dict(scores=scores,changes=list(contrasts(stored,refs,seed)),support=support,origins=changes)
    return payload,{folder.name:digest(folder/"verified.json") for folder,_,_ in clusters}


def run(name,i,stamp):
    if name!=f"R706-p{i}" or task_cpus()!=1:
        raise ValueError("Unexpected audit")
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    with timed(clock,"recheck"):
        data,parents = audit(i,stamp)
    for k,records in data.items():
        if records:
            table(dest/(k+".tsv"),records)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=f"p{i}",clock=clock,
             script=digest(__file__),protocol=stamp,parents=parents,counts={k:len(v) for k,v in data.items()},
             files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],int(sys.argv[2]),sys.argv[3])
