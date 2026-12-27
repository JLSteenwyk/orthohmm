"""R662. Fixed four-cell candidate-expansion contrasts and recovery overlays."""
from collections import defaultdict
import math
import os
import sys
from types import SimpleNamespace

import numpy as np

import orthohmm.orthohmm
import leidenalg._c_leiden
from common import ARCHIVE, HERE, REC, PHY, WORKING, digest, equivalent, frozen, labels, read, read_groups, write
import endpoint_audit as ep
import expansion_inputs as src
import expansion_phy as phy
from panel import rows
from reference import Dataset, native_pairs
from report import table
from scores import Outcome, paired
import ygob_confirmation as yeast


# The expanded unreconciled result is an intervention, not a prediction mode.
CELLS = ("seq","expanded_closure","original_phy","expanded_phy","seq_recovery","phy_recovery")
CONTRASTS = (("seq","expanded_closure"),("seq","original_phy"),
    ("expanded_closure","expanded_phy"),("original_phy","expanded_phy"),
    ("seq","seq_recovery"),("expanded_phy","phy_recovery"),
    ("seq_recovery","phy_recovery"),("original_phy","phy_recovery"))
PRF = ("precision","recall","f1")
BASE = {"seq":("control","seq"),"expanded_phy":("control","phy"),
        "seq_recovery":("recovery","seq"),"phy_recovery":("recovery","phy")}


def dataset(label):
    if label!="ygob":
        return Dataset(label)
    p = frozen(label)/"out"/WORKING/"high_sensitivity_checkpoint"
    names = (p/"gene_names.txt").read_text().splitlines()
    return SimpleNamespace(name=label,names=names,n=len(names),ids={k:i for i,k in enumerate(names)},
                           sp=np.load(p/"gene_to_species.npy",allow_pickle=False))


def read_phy(d,job,branch,script):
    root = REC/f"results/{job}-{d.name}"
    receipt = root/"verified.json"
    v = read(receipt)
    if (v["branch"]!=branch or v["pin"]!=phy.PIN or v["script"]!=digest(script)
            or v["dataset"]!=d.name or any(digest(root/k)!=sha for k,sha in v["files"].items())):
        raise ValueError("Tree receipt changed")
    out = root/"out"
    groups = labels(read_groups(out/WORKING/src.CLUSTERS,d.ids),d.n)
    hog = ([d.ids[g] for g in r["genes"].split(",")] for r in rows(out/PHY/phy.FILES[-1]))
    if not equivalent(groups,labels(hog,d.n)):
        raise ValueError("HOG and membership mismatch")
    pairs = native_pairs(out/PHY/phy.FILES[1],d.ids,d.sp)
    return groups,pairs,digest(receipt)


def products(d):
    original,_,files = ep.parse(d,"seq",None)
    pins = phy.spec(d.name)
    path = frozen(d.name,"seq")/"out"/WORKING/src.CLUSTERS
    expanded = frozen(d.name)/"out"/WORKING/src.CANDIDATES
    if (digest(path)!=pins["seed_sha"] or digest(expanded)!=pins["candidate_sha"]
            or not equivalent(original,labels(read_groups(path,d.ids),d.n))):
        raise ValueError("Not the original seed families")
    yield "seq",original,None,files["membership"]
    yield "expanded_closure",labels(read_groups(expanded,d.ids),d.n),None,pins["candidate_sha"]
    yield "original_phy",*read_phy(d,"R660","original",phy.__file__)
    merged, calls, receipt = read_phy(d,"R661","expanded",phy.__file__)
    expected, pairs, _ = ep.parse(d,"phy",None)
    if not equivalent(expected,merged) or not np.array_equal(calls,pairs):
        raise ValueError("Positive control failed")
    yield "expanded_phy",merged,calls,receipt
    for mode in ("seq","phy"):
        row, = [r for r in rows(HERE/"R222_ledger.tsv") if (r["dataset"],r["mode"])==(d.name,mode)]
        g, calls, _ = ep.parse(d,mode,row)
        yield mode+"_recovery",g,calls,row["execution"]


def checked(cell,endpoint,row):
    if cell not in BASE:
        return
    source = "R158_scores.tsv" if endpoint=="YGOB" else "R492_audit.tsv"
    expected, = [r for r in rows(HERE/source) if (r["arm"],r["mode"])==BASE[cell]
                 and r.get("endpoint","YGOB")==endpoint]
    for k in (*PRF,"tp","fp","fn","groups","singletons"):
        if not math.isclose(float(expected[k]),float(row[k]),rel_tol=0,abs_tol=1e-14):
            raise ValueError(("Baseline disagreement",cell,endpoint,k,expected[k],row[k]))


def delta(endpoint,a,b,prev,post,change,ci):
    row = dict(endpoint=endpoint,before=a,after=b,**change)
    if (change["retained_tp"]+change["lost_tp"]!=prev["tp"]
            or change["retained_tp"]+change["added_tp"]!=post["tp"]
            or change["retained_fp"]+change["removed_fp"]!=prev["fp"]
            or change["retained_fp"]+change["added_fp"]!=post["fp"]
            or prev["tp"]+prev["fn"]!=post["tp"]+post["fn"]):
        raise ValueError("Counts do not reconcile")
    for i,k in enumerate(PRF):
        v = post[k]-prev[k]
        if 'delta_'+k in change and change['delta_'+k]!=v:
            raise ValueError("Reversed comparison")
        row["delta_"+k] = v
        row[k+"_lo"] = None if ci is None else ci[0][i]
        row[k+"_hi"] = None if ci is None else ci[1][i]
    return row


def primary(d,panel,comparisons):
    stats = {}
    records = []
    for cell,g,pairs,source in panel:
        if cell in stats:
            raise ValueError("Duplicate cell")
        stats[cell] = {}
        general = ep.coverage(g,d.sp,pairs)
        for ref in d.refs:
            native = ref.qfo and pairs is not None
            result = Outcome(ref,pairs=pairs) if native else Outcome(ref,groups=g)
            stats[cell][ref.name] = result
            scope,kind = ep.labelled(ref)
            row = dict(cell=cell,endpoint=ref.name,unit="native" if native else "membership",
                source_sha=source,**result.summary,**general,reference_type=kind,**ep.mixture(g,scope),
                **ep.negative_counts(ref,len(result.fp)))
            checked(cell,ref.name,row)
            records.append(row)
    changes = []
    for ref in d.refs:
        for a,b in comparisons:
            start = stats[a][ref.name]
            final = stats[b][ref.name]
            changes.append(delta(ref.name,a,b,start.summary,final.summary,
                                 final.change(start),paired(ref,start,final)))
    return records,changes


def pillars(d,panel,comparisons):
    *_, refs, universe = yeast.ygob.preflight(ARCHIVE)
    if set(d.ids)!=universe:
        raise ValueError("Wrong YGOB universe")
    known = set(yeast.membership(refs))
    truth = yeast.projected(refs,universe)
    labels = {i:{d.ids[g] for g in family} for i,family in enumerate(refs.values())}
    records,observed,scores = {},{},{}
    for cell,g,pairs,source in panel:
        groups = defaultdict(list)
        for i,name in enumerate(d.names):
            groups[str(g[i])].append(name)
        score = yeast.score_groups(groups,refs,universe)
        scores[cell] = score
        observed[cell] = yeast.projected(groups,known)
        if (score["counts"]!=dict(tp=len(observed[cell]&truth),fp=len(observed[cell]-truth),
                                fn=len(truth-observed[cell])) or cell in records):
            raise ValueError("Pillar mismatch")
        fp = score["counts"]["fp"]
        n = len(known)*(len(known)-1)//2-len(truth)
        row = dict(cell=cell,endpoint="YGOB",unit="membership",source_sha=source,
                   **score["metrics"],**score["counts"],**ep.coverage(g,d.sp,pairs),
                   reference_type="pillar",**ep.mixture(g,labels),
                   fnr_raw=score["counts"]["fn"]/len(truth),fpr_raw=fp/n,negatives=n,tn_raw=n-fp)
        checked(cell,"YGOB",row)
        records[cell] = row
    changes = []
    for a in dict.fromkeys(k[0] for k in comparisons):
        also = [b for k,b in comparisons if k==a]
        sample = {k:scores[k] for k in (a,*also)}
        boot = yeast.paired_bootstrap(sample,baseline=a,replicates=20000,seed=61125)
        for b in also:
            by_k = boot["comparisons"][b]
            ci = [[by_k[k]["paired_95_percent_ci"][i]/100 for k in PRF] for i in (0,1)]
            changes.append(delta("YGOB",a,b,records[a],records[b],
                                 yeast.change(truth,observed[a],observed[b]),ci))
    return list(records.values()),changes


def evaluate(d,panel,cells,comparisons):
    compute = pillars if d.name=="ygob" else primary
    estimates, changes = compute(d,panel,comparisons)
    for epname in (["YGOB"] if d.name=="ygob" else [r.name for r in d.refs]):
        scores = [r["cell"] for r in estimates if r["endpoint"]==epname]
        diffs = [(r["before"],r["after"]) for r in changes if r["endpoint"]==epname]
        if sorted(scores)!=sorted(cells) or sorted(diffs)!=sorted(comparisons):
            raise ValueError("Incomplete contrasts")
    return estimates,changes


def run(name):
    label = name.split("-")[1]
    dest = REC/"results"/name
    dest.mkdir()
    d = dataset(label)
    metrics, contrasts = evaluate(d,products(d),CELLS,CONTRASTS)
    table(dest/"cells.tsv",metrics)
    table(dest/"differences.tsv",contrasts)
    write(dest/"verified.json",dict(dataset=label,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          files={k:digest(dest/k) for k in ("cells.tsv","differences.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
