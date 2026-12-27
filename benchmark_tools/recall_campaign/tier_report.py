"""R701: evidence composition, conditional on reporting, never a new scoring rule."""
from collections import defaultdict
from itertools import product

import numpy as np

from common import HERE
from endpoint_tables import keyed
from panel import rows
from report import table


FIELDS = ("predicted","tp","fp","unlabelled")
HIGH, MEDIUM, COMP, ISLAND = ("native_high","native_medium","hmm_complement","hmm_island")
SUPPORT = (HIGH, MEDIUM, COMP, ISLAND)
BOOT = 20_000


def basis(row):
    a, b = row["before"], row["after"]
    if (a not in (HIGH, MEDIUM,"none") or b not in (*SUPPORT,"none") or a==b=="none" or
            (b in (COMP,ISLAND) and a!="none") or row["directions"] not in ("0","1","2")):
        raise ValueError("Bad pair state")
    v = np.array([int(row[k]) for k in FIELDS], dtype=np.int64)
    if v.min()<0 or not v[0] or v[0]!=v[1:].sum():
        raise ValueError("Nonconserving pair counts")
    return v


def states(hist, old, new):
    for direction, proof, tag in (("before",old,"control"),("after",new,"recovery")):
        active = [r for r in hist if r[direction]!="none"]
        n = sum(int(r["predicted"]) for r in active)
        cross = sum(int(r["predicted"]) for r in active if r[direction] in (COMP,ISLAND))
        if n!=int(proof["predictions"]) or cross!=int(proof["cross"]) or proof["arm"]!=tag:
            raise ValueError("Inconsistent native counts")
    if old["search"]!=new["search"]:
        raise ValueError("Primary search mismatch")
    total = defaultdict(int)
    for r in hist:
        label = "added" if r["before"]=="none" else "lost" if r["after"]=="none" else "retained"
        v = basis(r)
        total[label+"_tp"] += int(v[1])
        total[("removed" if label=="lost" else label)+"_fp"] += int(v[2])
    return total


def empirical():
    scores = keyed(rows(HERE/"R493_deltas.tsv"),"mode","endpoint")
    proof = keyed(rows(HERE/"R700_proof.tsv"),"arm")
    data = defaultdict(list)
    for row in rows(HERE/"R700_bins.tsv"):
        data[row["endpoint"]].append(row)
    if data.keys()!={"VGNC","SwissTrees","TreeFam-A"}:
        raise ValueError("Incomplete QfO panel")
    inputs = None
    for endpoint,records in data.items():
        changes = states(records,proof["control",],proof["recovery",])
        metrics = scores["phy",endpoint]
        for field in ("retained_tp","retained_fp","added_tp","added_fp","lost_tp","removed_fp"):
            if changes[field]!=int(metrics[field]):
                raise ValueError(("Different QfO transition",endpoint,field))
        groups = {(r["before"],r["after"],r["directions"]):int(r["predicted"]) for r in records}
        if len(groups)!=len(records) or (inputs is not None and groups!=inputs):
            raise ValueError("Changed scoring population")
        inputs = groups
    return data


def simulated():
    proof = keyed(rows(HERE/"R699_proof.tsv"),"dataset","condition","seed","arm")
    masks = keyed((r for r in rows(HERE/"R653_overlap.tsv") if r["mode"]=="phy"),
                  "phase","condition","seed")
    cells = defaultdict(list)
    for row in rows(HERE/"R699_bins.tsv"):
        cells[row["dataset"],row["condition"],row["seed"]].append(row)
    if cells.keys()!=masks.keys() or len(cells)!=80 or len(proof)!=160:
        raise ValueError("Missing histories")
    data = defaultdict(list)
    for key,records in cells.items():
        if any(int(r["unlabelled"]) for r in records):
            raise ValueError("Simulation truth missing")
        stats = states(records,proof[(*key,"control")],proof[(*key,"recovery")])
        for change,mask in (("added","01"),("retained","11"),("lost","10")):
            truth = sum(int(masks[key]["true_"+mask+b]) for b in "01")
            errors = sum(int(masks[key]["false_"+mask+b]) for b in "01")
            bad = ("removed" if change=="lost" else change)+"_fp"
            if (stats[change+"_tp"],stats[bad])!=(truth,errors):
                raise ValueError(("Simulation transitions changed",key))
        data[key[0]].extend(records)
    return data


def describe(counts, samples):
    """Pool counts, not per-history scores. Empty classes have no precision."""
    calls, true, false, unknown = map(int,counts.sum(axis=0))
    total = true+false
    out = dict(predicted=calls,tp=true,fp=false,unlabelled=unknown,
               labelled_fraction=total/calls if calls else None,
               observed_ppv=true/total if total else None)
    present,low,high = None,None,None
    if samples is not None:
        x,y = (samples@counts[:,1:3].astype(float)).T
        present = int((x+y>0).sum())
        if present:
            low,high = np.quantile(x[x+y>0]/(x+y)[x+y>0],[.025,.975])
    return dict(**out,defined_draws=present,low=low,high=high)


def split(record):
    prev, now = record["before"],record["after"]
    if prev!="none":
        yield "control",prev
    if now!="none":
        yield "recovery",now
    if prev=="none":
        yield "added",now
    if now=="none":
        yield "removed",prev
    if prev!=now:
        yield "transition",prev+"_to_"+now


def summarize(dataset, data, samples=None):
    empirical = samples is None
    seeds = [None] if empirical else sorted({r["seed"] for r in data})
    families = {s:i for i,s in enumerate(seeds)}
    summary = defaultdict(lambda:np.zeros((len(seeds),len(FIELDS)),dtype=np.int64))
    for r in data:
        i = families[r.get("seed")]
        d = r["directions"]
        counts = basis(r)
        for event,channel in split(r):
            for kind in (channel,"all"):
                for support in ("any",d):
                    summary[event,kind,support][i] += counts
    for (event,channel,support),counts in sorted(summary.items()):
        result = describe(counts,samples)
        yield dict(study=dataset,event=event,source=channel,primary_directions=support,
                   seeds=None if empirical else len(seeds),**result)


def run():
    out, specific = [], []
    for e, records in empirical().items():
        out.extend(summarize(e,records))
    rng = np.random.default_rng(61127)
    phases = simulated()
    for phase, n in (("final",10),("additional_large",5)):
        data = phases[phase]
        weights = rng.multinomial(n,np.full(n,1/n),size=BOOT)
        out.extend(summarize(phase,data,weights))
        for condition in sorted({r["condition"] for r in data}):
            sub = [r for r in data if r["condition"]==condition]
            for r in summarize(phase,sub,weights):
                if r["primary_directions"]=="any":
                    specific.append(dict(condition=condition,**r))
    table(HERE/"R701_evidence.tsv",out)
    table(HERE/"R701_conditions.tsv",specific)


if __name__=="__main__":
    run()
