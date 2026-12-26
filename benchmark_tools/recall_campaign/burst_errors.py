"""R386. Attribute R372 additions to annotated neutral duplication events, not training features."""
from collections import Counter
import os
import sys

import numpy as np
from common import REC,WORKING,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table
import burst_panel as sim

BASE = REC/"results/R372-bursts"


def classify(x,y):
    i,origin,track = x
    j,other,copy = y
    if i!=j:
        return "different_loci"
    if origin!=other:
        return "ancestral_copies"
    if track is None and copy is None:
        return "ordinary"
    if track is None or copy is None:
        return "outgroup"
    if track==copy:
        return "same_track"
    return "different_track"


def audit(trial,folder):
    seed = int(trial["seed"])
    condition = trial["condition"]
    root = folder/trial["case"]
    path = sim.ROOT/str(seed)
    ordinary = read(path/trial["case"]/"truth.json")
    if digest(path/"histories.json")!=ordinary["chronology"]:
        raise ValueError("Source drift")
    truth = {tuple(p) for p in ordinary["ortholog_pairs"]}
    events = read(path/"histories.json")
    tags = {k:(event["index"],j,c) for event in events for k,(_,j,c) in event["origins"].items()}
    names = (root/"phy"/"out"/WORKING/"high_sensitivity_checkpoint"/"gene_names.txt").read_text().splitlines()
    if sorted(names)!=sorted(tags) or len(names)!=len(tags):
        raise ValueError("Incompatible input")
    links = []
    if trial["active"]=="True":
        with np.load(root/"overlay/projection.npz") as z:
            links = [(names[i],names[j]) for i,j in zip(*np.divmod(z["extra"],len(names)))]
    observed = Counter()
    units,bad,genes = Counter(),Counter(),Counter()
    for x,y in links:
        relation = classify(tags[x],tags[y])
        expected = relation in ("outgroup","ordinary","same_track")
        if (tuple(sorted((x,y))) in truth)!=expected:
            raise ValueError("Event label and truth differ")
        observed[relation] += 1
        locus = tuple(sorted((tags[x][0],tags[y][0])))
        units[locus] += 1
        if not expected:
            bad[locus] += 1
            genes.update((x,y))
    tp = sum(observed[r] for r in ("ordinary","outgroup","same_track"))
    if (tp!=int(trial["added_tp"]) or len(links)-tp!=int(trial["added_fp"]) or
        len(links)!=int(trial["additional"])):
        raise ValueError("Different additions")
    return dict(taxa=int(trial["taxa"]),seed=seed,condition=condition,active=trial["active"],
                loci=len(units),error_loci=len(bad),worst_locus=max(bad.values(),default=0),
                repeated_genes=sum(k>1 for k in genes.values()),worst_gene=max(genes.values(),default=0),
                **{r:observed[r] for r in ("ordinary","outgroup","same_track","different_track",
                              "ancestral_copies","different_loci")},delta_precision=float(trial["d_precision"]),
                delta_burst_precision=float(trial["subset"]),delta_recall=float(trial["d_recall"]))


def contrast(items):
    for taxa in sim.SEEDS:
        for condition in sim.RATES:
            group = [r for r in items if r["taxa"]==taxa and r["condition"]==condition]
            if not group:
                raise ValueError("Absent condition")
            for field in ("delta_burst_precision","delta_precision","delta_recall"):
                values = np.array([r[field] for r in group])
                for r,value in zip(group,values):
                    yield dict(taxa=taxa,condition=condition,removed=r["seed"],metric=field,
                            full=np.mean(values),omitted=(values.sum()-value)/(len(group)-1),individual=value)


def run(dest):
    source(BASE)
    dest.mkdir()
    attempts = list(rows(BASE/"attempts.tsv"))
    scores = {(r["case"],r["block"]):r for r in rows(BASE/"scores.tsv") if r["endpoint"]=="native"}
    audits,clock = [],{}
    for r in attempts:
        if r["status"]!="complete":
            raise ValueError("Unexpected refusal")
        case = r["case"]
        taxa = int(r["taxa"])
        i = sim.SEEDS[taxa].index(int(r["seed"]))
        folder = REC/f"results/R371-x{taxa}p{i}"
        source(folder)
        with timed(clock,case):
            row = dict(r)
            row.update(scores[case,"all"])
            row["subset"] = scores[case,"burst"]["d_precision"]
            audits.append(audit(row,folder))
    if len(audits)!=24:
        raise ValueError("Lost a history")
    table(dest/"audit.tsv",audits)
    table(dest/"sensitivity.tsv",list(contrast(audits)))
    write(dest/"verified.json",dict(dataset="bursts",source=digest(__file__),clock=clock,
          inputs=digest(BASE/"verified.json"),job=os.environ["SLURM_JOB_ID"],
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
