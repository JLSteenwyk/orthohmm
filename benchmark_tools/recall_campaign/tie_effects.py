"""R898. Audit the directions separately; no choice between labeling conventions."""
from collections import defaultdict
from itertools import product
from statistics import fmean

from common import HERE
from endpoint_tables import keyed
from report import table
from representation_summary import one_score
from validation_register import M, records


KEY = ("case","kind","mode","arm")
ROL = (*KEY,"switch")
CELLS = {("seq","recovery"):("sham","R"), ("phy","control"):("sham","T"),
         ("phy","recovery"):("sham","R","T","RT")}
DIRECTIONS = ("matched","genes")
NUM = ("original","switched","resolved","induced","remaining")


def distance(row,a,b,c):
    old,new,yes,no,left = (int(row[k]) for k in NUM)
    if min(old,new,yes,no,left)<0 or old<yes or yes+no!=new or old-yes+no!=left:
        raise ValueError("Unbalanced difference sets")
    for x,y,n in ((a,b,old),(a,c,new),(b,c,left)):
        p,q = int(x["predicted_pairs"]),int(y["predicted_pairs"])
        if ((n==0)!=(x["calls"]==y["calls"]) or (p+q-n)%2 or n>p+q or
                n<abs(int(x["tp"])-int(y["tp"]))+abs(int(x["fp"])-int(y["fp"]))):
            raise ValueError("Incompatible distance or identity")
    return dict(**{k:int(row[k]) for k in NUM},base_changed=int(old>0),cell_changed=int(new>0),
                resolved_all=int(old>0 and not left),unresolved=int(left>0),
                induced_cases=int(no>0),new_cases=int(not old and left>0),
                closer=int(left<old),further=int(left>old),
                **{k:float(c[m])-float(a[m]) for m,k in zip(M,("dP","dR","dF"),strict=True)})


def detail():
    before = keyed(records("R783_scores"),*KEY)
    prior = keyed(records("R783_artifacts"),*KEY)
    start = keyed(records("R896_attempts"),*ROL)
    runs = keyed(records("R897_scores"),*ROL)
    tags = keyed(records("R897_artifacts"),*ROL)
    diff = keyed(records("R897_distances"),*ROL)
    cases = {r[0] for r in before}
    expected = {(case,kind,mode,arm,code) for case,kind in product(cases,DIRECTIONS)
                for (mode,arm),options in CELLS.items() for code in options}
    if len(expected)!=1280 or any(set(d)!=expected for d in (runs,tags,start,diff)):
        raise ValueError("Missing or duplicated cell")
    for key in sorted(runs):
        case,kind,mode,arm,code = key
        orig = key[:-1]
        other = (case,DIRECTIONS[1-DIRECTIONS.index(kind)],mode,arm)
        a,b,c = before[orig],before[other],runs[key]
        z,x = tags[key],tags[(*orig,"sham")]
        for data in (start[key],z,c,diff[key]):
            if data["dataset"]!=a["dataset"] or any(data[k]!=a[k] for k in ("phase","seed","condition") if k in data):
                raise ValueError("Wrong attempt or shard")
        if start[key]["status"]!="complete" or start[key]["code"]!="0" or start[key]["cpus"]!="4":
            raise ValueError("Not a completed exposure")
        one_score(c,int(a["tp"])+int(a["fn"]))
        if (z["calls"]!=c["calls"] or z["hits"]!=prior[orig]["hits"] or
                any(z[k]!=prior[orig][k] for k in ("edges","candidates","guide","aligned","unrooted"))
                or (code=="sham" and any(z[k]!=prior[orig][k] for k in ("raw","recovery","calls")))
                or ("T" not in code and (z["old_roots"]!=z["new_roots"] or z["rooted"]!=x["rooted"]))
                or ("R" in code and z["exchangeable"]=="0" and
                    c["calls"]!=runs[(*orig,"T" if "T" in code else "sham")]["calls"])):
            raise ValueError("Non-identical inputs, sham or invariant")
        row = distance(diff[key],a,b,c)
        if code=="sham" and row["switched"]:
            raise ValueError("Non-identical sham")
        yield dict(**{k:c[k] for k in ("phase","seed","condition",*ROL)},
                   tested=int(z["trees"]),switched_roots=int(z["switched_roots"]),
                   representatives=int(z["reps"]),exchangeable=int(z["exchangeable"]),
                   **row)


def run():
    items = list(detail())
    groups = defaultdict(list)
    for row in items:
        if row["switch"]!="sham":
            key = tuple(row[k] for k in ("phase","kind","mode","arm","switch"))
            groups[key].append(row)
    summary = []
    for (phase,kind,mode,arm,code),rows in sorted(groups.items()):
        expected,history = {"final":(70,10),"additional_large":(10,5)}[phase]
        if len(rows)!=expected or len({r["seed"] for r in rows})!=history:
            raise ValueError("Unbalanced replication")
        counts = {k:sum(r[k] for r in rows) for k in rows[0] if isinstance(rows[0][k],int)}
        delta = {}
        for key in ("dP","dR","dF"):
            # Balanced grid; each history contributes the same number of conditions.
            by_seed = defaultdict(list)
            for row in rows:
                by_seed[row["seed"]].append(row[key])
            if len({len(v) for v in by_seed.values()})!=1:
                raise ValueError("Missing cell within history")
            delta[key] = fmean(fmean(v) for v in by_seed.values())
            delta[key+"_maxabs"] = max(abs(r[key]) for r in rows)
        summary.append(dict(phase=phase,kind=kind,mode=mode,arm=arm,switch=code,
                            contrasts=expected,histories=history,**counts,**delta))
    if len(summary)!=20:
        raise ValueError("Wrong contrasts")
    table(HERE/"R898_details.tsv",items)
    table(HERE/"R898_effects.tsv",summary)


if __name__=="__main__":
    run()
