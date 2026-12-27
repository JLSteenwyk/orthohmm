"""R668. Re-score the archived calls, allowing overlapping and partial memberships."""
from collections import Counter,defaultdict
import math
import os
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from common import HERE, REC, digest, read, task_cpus, timed, write
from endpoint_audit import parse as cli
import matched_sources as src
from paired_competitor import parse as read_pairs
from panel import load, rows
from reference import Dataset
from report import table
from scores import Outcome
from benchmark_tools.audit_ob_orthofinder_provenance import read_groups
from benchmark_tools.normalize_three_kingdoms_orthogroups import iter_fastoma, iter_orthomcl
from benchmark_tools.orthobench_stage_diagnostics import read_clusters
from benchmark_tools.restore_orthofinder_ids import orthofinder_identifier
from benchmark_tools.score_matched_comparator_groups import native_groups


PIN = "bbd13b394862f980bab0510a79dde7ad1dfb74cfc1e539fb59cc9fe9c8d83fee"
OPPONENTS = tuple(src.MAP.values())
OUR = ("OrthoHMM2-Seq","OrthoHMM2-Phy")
PRF = ("precision","recall","f1")


def memberships(d,path,parser):
    ids = d.ids
    if parser=="of_native":
        # Only the OrthoBench source is the original, un-restored OF table.
        if d.name=="ob":
            ids = {orthofinder_identifier(g):k for g,k in d.ids.items()}
            if len(ids)!=d.n:
                raise ValueError("Nonunique restored identifier")
        groups = read_groups(path,True)
    elif parser=="flat":
        groups = read_groups(path,False)
    elif parser=="named":
        groups = native_groups(path)
    elif parser=="read_clusters":
        groups = read_clusters(path)
    elif parser in ("iter_fastoma","iter_orthomcl"):
        f = iter_fastoma if parser=="iter_fastoma" else iter_orthomcl
        groups = (genes for _,genes in f(path))
    else:
        raise ValueError("Unknown group format")
    for raw in groups:
        encoded = {ids[x] for x in raw}
        if not encoded or len(encoded)!=len(raw):
            raise ValueError("Invalid group")
        yield encoded


def joined(ref,groups):
    # Do NOT take a transitive closure over shared members. Count each
    # relationship once, within the eligible comparison for each reference.
    adjacent = defaultdict(set)
    seen = Counter()
    total = 0
    for group in groups:
        total += 1
        seen.update(group)
        inside = group & ref.selected
        for x in inside:
            adjacent[x].update(group if ref.name=="OrthoBench" else inside)
    if not total or not ref.positive.all():
        raise ValueError("Expected a nonempty membership comparison")
    pred = np.array([y in adjacent[x] for x,y in zip(ref.x,ref.y,strict=True)],bool)
    if ref.name=="OrthoBench":
        fp = {(i,x,y) for i,members in ref.groups.items() for x in members
              for y in adjacent[x] if y not in members and y not in ref.excluded[i]}
    elif ref.name=="Three Kingdoms":
        fp = {(x,y) for x in ref.owner for y in adjacent[x] if x<y and ref.owner[x]!=ref.owner[y]}
    else:
        raise ValueError("Do not substitute membership for native pairs")
    return Outcome(ref,pred=pred,fp=fp),dict(groups=total,overlap=sum(n>1 for n in seen.values()),
                                                assigned=len(seen))


def predictions(d,item,path):
    if d.name=="qfo":
        with path.open() as f:
            keys = read_pairs(f,d.ids,d.sp,int(item["expected"]))
        result = {ref.name:Outcome(ref,pairs=keys) for ref in d.refs}
        return result,dict(pairs=len(keys))
    ref, = d.refs
    result,profile = joined(ref,memberships(d,path,item["parser"]))
    for k,v in (("expected","groups"),("overlap","overlap")):
        if item[k] is not None and item[k]!=profile[v]:
            raise ValueError("Membership inventory mismatch")
    return {ref.name:result},profile


def matched(reference,values,expected):
    error = max(abs(x-y) for x,y in zip(values,expected,strict=True))
    if (len(values)!=3 or not all(math.isfinite(x) and 0<=x<=1 for x in (*values,*expected))
            or error>1e-11):
        raise ValueError(("Score disagrees with historical panel",reference,values,expected))
    return error


def ours(d,key):
    mode = "phy" if key==OUR[1] else "seq"
    ledger, = (r for r in rows(HERE/"R222_ledger.tsv") if (r["dataset"],r["mode"])==(d.name,mode))
    for arm,receipt in (("control",None),("recovery",ledger)):
        g, calls, docs = cli(d,mode,receipt)
        for ref in d.refs:
            outcome = Outcome(ref,pairs=calls) if ref.qfo and mode=="phy" else Outcome(ref,groups=g)
            previous, = (r for r in rows(HERE/"R492_audit.tsv") if
                (r["mode"],r["arm"],r["endpoint"])==(mode,arm,ref.name))
            if (any(int(previous[k])!=outcome.summary[k] for k in ("tp","fp","fn"))
                    or any(previous[k]!=v for k,v in docs.items())):
                raise ValueError("Unmatched OrthoHMM2 calls")
            matched((key,arm,ref.name),outcome.score,tuple(float(previous[k]) for k in PRF))
            yield arm,ref.name,outcome,docs.get("pairs",docs["membership"])


def patterns(others,old,new):
    """Keep joint incidence, not independent counts against each rival."""
    n = len(new.tp)
    masks = np.zeros(n,dtype=np.uint16)
    errors = defaultdict(int)
    for i,r in enumerate(others):
        if r.ref is not new.ref or len(r.tp)!=n:
            raise ValueError("Different reference universe")
        masks[r.tp] |= 1<<i
        for fp in r.fp:
            errors[fp] |= 1<<i
    for fp in old.fp | new.fp:
        errors.setdefault(fp,0)
    counts = Counter()
    for i in np.flatnonzero(new.ref.positive):
        counts["positive",int(old.tp[i]),int(new.tp[i]),int(masks[i])] += 1
    for fp,mask in errors.items():
        counts["false_call",int(fp in old.fp),int(fp in new.fp),mask] += 1
    for (truth,before,after,mask),count in sorted(counts.items()):
        yield dict(kind=truth,control=before,recovery=after,other_mask=mask,
                   supporting=mask.bit_count(),count=count)


def arms(label):
    lock = HERE/"R667_inventory.tsv"
    if (digest(lock)!=PIN or digest(src.__file__)!=read(REC/"results/R667-all/verified.json")["script"]):
        raise ValueError("Changed prediction manifest")
    left = {r["configuration"]:r for r in rows(lock) if r["study"]==label}
    for row,path in src.verify(label):
        stored = left.pop(row["configuration"])
        if {"dataset":"all",**{k:"NA" if v is None else str(v) for k,v in row.items()}}!=stored:
            raise ValueError("Prediction declaration changed")
        yield row,path
    if left:
        raise ValueError("Absent methods")


def run(name):
    label = name.split("-")[1]
    if task_cpus()!=1:
        raise ValueError("Use a single scorer")
    dest = REC/"results"/name
    dest.mkdir()
    panel = load()
    timing,states,scores,units,overlaps = {},defaultdict(dict),[],[],[]
    with timed(timing,"inputs"):
        d = Dataset(label)
    for row,path in arms(label):
        key = row["configuration"]
        with timed(timing,key):
            estimates,profile = predictions(d,row,path)
        for e,record in estimates.items():
            error = matched((key,e),record.score,panel[key][e])
            states[e][key] = record
            scores.append(dict(configuration=key,endpoint=e,arm="external",**record.summary,
                            max_discrepancy=error,source=row["sha256"],**profile))
    for key in OUR:
        with timed(timing,key):
            for arm,e,record,sha in ours(d,key):
                states[e][key if arm=="recovery" else key+"_control"] = record
                scores.append(dict(configuration=key,endpoint=e,arm=arm,**record.summary,
                                max_discrepancy=0.,source=sha))
    for ref in d.refs:
        e = ref.name
        obs = states[e]
        for key in (*OPPONENTS,*OUR):
            # R000 family resampling only. Within-BUSCO FP half to each family.
            if e in ("OrthoBench","SwissTrees","Three Kingdoms"):
                for i,(tp,fp,fn) in enumerate(obs[key].counts):
                    units.append(dict(endpoint=e,configuration=key,index=i,tp=tp,fp=fp,fn=fn,
                                      weight=ref.weights[i]))
        for key in OUR:
            for p in patterns([obs[k] for k in OPPONENTS],obs[key+"_control"],obs[key]):
                overlaps.append(dict(endpoint=e,configuration=key,**p))
    outputs = {"scores":scores,"units":units,"agreement":overlaps}
    for stem,data in outputs.items():
        table(dest/(stem+".tsv"),data)
    write(dest/"verified.json",dict(dataset=label,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
            lock=PIN,order=OPPONENTS,timing=timing,files={k+".tsv":digest(dest/(k+".tsv")) for k in outputs}))


if __name__=="__main__":
    run(sys.argv[1])
