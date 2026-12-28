"""R1002. Reconcile seed, forced, unresolved and withheld relations by scoring unit."""
from collections import Counter

from common import HERE
from donor_effects import evaluate
from endpoint_tables import keyed
from report import table
from validation_register import records


SEED = 61999
SOURCES = ("clear","one","quartet")
ORDER = ("seeds","closure","structural","supported","third","dispersed")
KEYS = ("upper","source","within","between")
PARTS = [("unreached",0)]+[(k,i) for k in ("seed","propagated") for i in range(4)]


def selected(source,part,veto):
    yield "tiered"
    if part=="unreached":
        return
    if source=="clear":
        if part=="seed":
            yield "seeds"
        yield "closure"
        if not veto&1:
            yield "structural"
    if not veto:
        yield ORDER[3+SOURCES.index(source)]


def history(rounds,sizes):
    lengths = {}
    if {r["source"] for r in rounds}!=set(SOURCES):
        raise ValueError("Source list")
    for i,source in enumerate(SOURCES):
        rows = sorted((r for r in rounds if r["source"]==source),key=lambda r:int(r["step"]))
        counts = Counter()
        for step,r in enumerate(rows):
            assigned = [int(r[k]) for k in ("kept","paths","opposed","both")]
            why = [int(r["cause_"+str(k)]) for k in range(8)]
            n = int(r["chosen"])
            if (int(r["step"])!=step or min(assigned+why)<0 or sum(assigned)!=n or
                    sum(why)!=n or (not step and why[0]!=n) or (step and (why[0] or not n))):
                raise ValueError("Invalid propagation")
            for v,count in enumerate(assigned):
                counts["propagated" if step else "seed",v] += count
        if any(counts[k]!=sizes[(source,*k)] for k in PARTS[1:]):
            raise ValueError("Different vote inventory")
        lengths[ORDER[3+i]] = len(rows)
    return dict(lengths,seeds=0,closure=0,structural=lengths["supported"])


def totals(rows,targets):
    grid = keyed(rows,"source","origin","veto","endpoint","unit")
    keys = set((ep,u) for _,ep,u in targets)
    if len(keys)!=20 or len(grid)!=len(SOURCES)*len(PARTS)*len(keys):
        raise ValueError("Unit grid")
    sizes,cover = {},{}
    counts = Counter()
    for source in SOURCES:
        for part,veto in PARTS:
            sig = source,part,veto
            for ep,u in keys:
                row = grid[source,part,str(veto),ep,u]
                n,assessed,tp,fp = (int(row[k]) for k in ("offers","assessed","added_tp","added_fp"))
                if (min(n,assessed,tp,fp)<0 or assessed>n or tp>assessed or fp>assessed or
                        n!=sizes.setdefault(sig,n) or assessed!=cover.setdefault((*sig,ep),assessed)):
                    raise ValueError("Exposure")
                for name in selected(source,part,veto):
                    before = targets[name,ep,u]
                    if any(before["old_"+k]!=targets["tiered",ep,u]["old_"+k] for k in ("tp","fp","fn")):
                        raise ValueError("Counterfactual")
                    counts[source,name,ep,u,"tp"] += tp
                    counts[source,name,ep,u,"fp"] += fp
    for (source,name,ep,u,k),value in counts.items():
        old = targets[name,ep,u]
        if (int(old["old_"+k])+value!=int(old[k]) or
                (k=="tp" and int(old["old_fn"])-value!=int(old["fn"]))):
            raise ValueError("Misassigned assessments")
    return sizes,cover


def exposure(cells,rounds,targets,products,scores):
    sizes,cover = totals(cells,targets)
    lengths = history(rounds,sizes)
    prior = products["tiered",]
    for name in ORDER:
        row = products[name,]
        if (row["source"]!=prior["additions"] or row["upper"]!=prior["added"]
                or row["old_calls"]!=prior["old_calls"] or row["old_groups"]!=prior["old_groups"]
                or int(row["within"])+int(row["between"])!=int(row["added"])):
            raise ValueError("Input product")
    detail = []
    for source in SOURCES:
        for name in ("tiered",*ORDER):
            parts = [(o,v) for o,v in PARTS if name in selected(source,o,v)]
            if not parts:
                continue
            n = sum(sizes[source,o,v] for o,v in parts)
            if n!=int(products[name,]["added"]):
                raise ValueError("Addition count")
            for ep in ("VGNC","SwissTrees","TreeFam-A"):
                score = scores[name,ep]
                records_in_scope = [r for r in cells if r["source"]==source and r["endpoint"]==ep
                                    and (r["origin"],int(r["veto"])) in parts]
                assessed = sum(cover[source,o,v,ep] for o,v in parts)
                if (assessed!=int(score["added_scored_keys"]) or n-assessed!=int(score["added_unscored"])
                        or any(sum(int(r[k]) for r in records_in_scope)!=int(score[k])
                               for k in ("added_tp","added_fp"))):
                    raise ValueError("Coverage mismatch")
                for org in ("seed","propagated","unreached"):
                    if not any(o==org for o,v in parts):
                        continue
                    total = sum(sizes[source,o,v] for o,v in parts if o==org)
                    seen = sum(cover[source,o,v,ep] for o,v in parts if o==org)
                    tp,fp = [sum(int(r[key]) for r in records_in_scope if r["origin"]==org)
                             for key in ("added_tp","added_fp")]
                    detail.append(dict(source=source,rule=name,origin=org,endpoint=ep,added=total,
                                       scored_keys=seen,unscored=total-seen,tp=tp,fp=fp,
                                       ppv=tp/(tp+fp) if tp+fp else None))
    return lengths,detail


def run():
    def compare(kind,*keys):
        rows = records("R1000_"+kind)
        primary = keyed(rows,*keys)
        others = keyed(rows+records("R995_"+kind,rule="tiered"),*keys)
        return primary,others
    audit,products = compare("audit","rule")
    scores,measured = compare("scores","rule","endpoint")
    units,observations = compare("units","rule","endpoint","unit")
    checks = keyed(records("R1001_checks"),"rule","endpoint")
    lengths,detail = exposure(records("R1001_origins"),records("R1000_rounds"),
                              observations,products,measured)
    results = evaluate(ORDER,SEED,"supported",audit,checks,scores,units,lengths,KEYS)
    for key,rows in zip(("panel","effects","paired","origins"),(*results,detail),strict=True):
        table(HERE/("R1002_"+key+".tsv"),rows)


if __name__=="__main__":
    run()
