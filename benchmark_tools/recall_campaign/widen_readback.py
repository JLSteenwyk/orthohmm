"""Verify R472 additions from partitions and compute seed-paired contrasts."""
import numpy as np

import widen_transfer as tr
from common import HERE,REC,WORKING,digest,read
from other_reports import collect
from panel import rows
from partial_review import source
from report import table
from stress_report import paired,CONDITIONS


def criteria(group):
    keys = {(r["condition"],int(r["seed"])) for r in group}
    seeds = {s for _,s in keys}
    if len(group)!=20 or len(seeds)!=10 or keys!={(c,s) for c in CONDITIONS for s in seeds}:
        raise ValueError("Expected ten history pairs")
    data = [r for c in (*CONDITIONS,"both")
            for r in paired(tr.CHOICE,c,[v for v in group if c in ("both",v["condition"])])]
    active = len({r["seed"] for r in group if int(r["extra"])})
    lowest = min(r["delta"] for r in data)
    return data,dict(active=active,lowest=lowest,advance=active>=2 and lowest>=0)


def review():
    seal = tr.lock()
    collect("R472",[f"p{i}" for i in range(4)],["scores"])
    all_cases = {24:[],40:[]}
    for job in rows(HERE/"R472_jobs.tsv"):
        label = job["dataset"]
        folder = REC/f"results/R472-{label}"
        rec = source(folder,job["sha256"])
        if rec["lock"]!=seal:
            raise ValueError("Changed selection")
        for size in all_cases:
            path,sha,items = tr.parent(int(label[1:]),size)
            if rec["parents"][str(size)]!=sha:
                raise ValueError("Changed input")
            expected = {r["case"]:r for r in rows(path/"attempts.tsv")}
            for row in rows(folder/"scores.tsv"):
                if int(row["taxa"])!=size:
                    continue
                name = row["condition"]+"_"+row["seed"]
                ctl = expected.pop(name)
                p = folder/name/"placements.npz"
                if digest(p)!=row["projection"]:
                    raise ValueError("Changed result")
                cp = path/name/"out"/WORKING/"high_sensitivity_checkpoint"
                names = (cp/"gene_names.txt").read_text().splitlines()
                ids = dict(zip(names,range(len(names))))
                sp = np.load(cp/"gene_to_species.npy")
                with np.load(p) as z:
                    pairs = [tr.trial.closure(z[k],sp) for k in ("control","challenger")]
                n = len(ids)
                truth = read(items[name]["truth"])["ortholog_pairs"]
                ref = np.asarray(sorted(min(ids[x],ids[y])*n+max(ids[x],ids[y]) for x,y in truth),np.int64)
                before,after = [tr.trial.summary(v,ref) for v in pairs]
                if len(np.setdiff1d(*pairs)) or len(pairs[1])-len(pairs[0])!=int(row["extra"]):
                    raise ValueError("Unexpected pair change")
                if any(abs(float(ctl[k])-v)>1e-14 or abs(float(row[k])-after[k])>1e-14 or
                       abs(float(row["d_"+k])-(after[k]-v))>1e-14 for k,v in before.items()):
                    raise ValueError("Changed readback")
                all_cases[size].append(row)
            if expected:
                raise ValueError("Missing input")
    summary,gates = [],[]
    for size,group in all_cases.items():
        data,decision = criteria(group)
        summary.extend(dict(taxa=size,**v) for v in data)
        gates.append(dict(taxa=size,**decision))
    table(HERE/"R472_intervals.tsv",summary)
    table(HERE/"R472_gates.tsv",gates)
    print(gates)


if __name__=="__main__":
    review()
