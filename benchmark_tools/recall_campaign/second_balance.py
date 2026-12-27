"""R834b. Verify raw positive and observed error paths. Not an F1 estimator."""
from itertools import product

from common import HERE
from report import table
from validation_register import records


STAGES = ("represented", "singleton", "not_chosen", "no_proposal", "other_target",
          "below_cutoff", "hit")
POS = ("retained_tp","added_tp","lost_tp","missed_both")
ERR = ("retained_fp","removed_fp","added_fp")
SOURCES = ("primary","supplement_only","neither")


def channel(r):
    if r["primary"]=="1":
        return "primary"
    return "supplement_only" if r["stage"]=="hit" else "neither"


def verify_rows(data,fields):
    seen = set()
    for r in data:
        forced = r.get("forced")
        key = r["primary"],r["stage"],forced
        values = [int(r[k]) for k in fields]
        if (key in seen or r["primary"] not in ("0","1") or r["stage"] not in STAGES
                or min(values)<0 or sum(values)==0):
            raise ValueError("Malformed or repeated cell")
        if fields==POS and (forced not in ("available","unavailable","weak")
               or (r["primary"]=="1" and forced=="weak")
               or (r["stage"] in STAGES[:3] and forced=="available")
               or (r["stage"]=="hit" and forced!="available")):
            raise ValueError("Impossible forced support")
        seen.add(key)


def combine(pos,neg,expected,primary,links,excluded=()):
    verify_rows(pos,POS)
    verify_rows(neg,ERR)
    channels = []
    # R649 masks within-species QfO evidence; R833 records even such hits.
    # Keep all labels in the denominator, but do not count these as direct
    # opportunities for a cross-species inference.
    pos = [dict(r) for r in pos]
    within = 0
    for omission in excluded:
        cell, = (r for r in pos if r["primary"]==omission["primary"] and
                 r["forced"]==omission["forced"] and r["stage"]=="represented")
        n = int(omission["n"])
        if n<=0 or n>int(cell["missed_both"]):
            raise ValueError("Ineligible labels not in original counts")
        cell["missed_both"] = int(cell["missed_both"])-n
        within += n
    for kind in SOURCES:
        totals = {k:sum(int(r[k]) for r in data if channel(r)==kind)
                  for data,keys in ((pos,POS),(neg,ERR)) for k in keys}
        totals["fn"] = totals["missed_both"]+totals["lost_tp"]
        if links is not None:
            evidence = [r for r in links if r["support"]==kind]
            if (sorted(r["source"] for r in evidence)!=["hmm_complement","hmm_island","native_medium"]
                    or any(totals["added_"+k]!=sum(int(r[k]) for r in evidence)
                                         for k in ("tp","fp"))):
                raise ValueError("Changed QfO additions")
        channels.append(dict(support=kind,**totals))
    all_counts = {k:sum(row[k] for row in channels) for k in POS+ERR}
    size = sum(all_counts[k] for k in POS)+within
    if (any(all_counts[k]!=int(expected[k]) for k in POS[:3]+ERR)
            or size!=int(expected["positive_n"]) or size!=int(primary["references"])
            or sum(channels[0][k] for k in POS)!=int(primary["supported"])):
        raise ValueError("Count conservation")
    remaining = sum(row["fn"] for row in channels)+within
    def count(r):
        return int(r["missed_both"])+int(r["lost_tp"])
    other = [r for r in pos if channel(r)=="neither"]
    trace = {s:sum(count(r) for r in other if r["stage"]==s) for s in STAGES[:-1]}
    limits = {s:sum(count(r) for r in other if r["forced"]==s)
              for s in ("weak","unavailable","available")}
    if (sum(trace.values())!=channels[2]["fn"] or sum(limits.values())!=channels[2]["fn"]
            or limits["available"]>sum(trace[s] for s in STAGES[3:6])):
        raise ValueError("Lost unsupported pairs")
    return channels, dict(fn=remaining,within_species=within,**{r["support"]:r["fn"] for r in channels},
                          **trace,**limits)


def design(ds):
    a, = records("R832_design",dataset=ds)
    b = records("R832_targets",dataset=ds)
    c, = records("R327_identity",dataset=ds)
    if (sorted(int(r["taxon"]) for r in b)!=list(range(int(a["targets"])))
            or any(not 0<=int(r["hits"])<=int(r["n"])<=int(r["queries"])<=int(a["queries"]) for r in b)
            or any(sum(int(r[k]) for r in b)!=int(a[j]) for k,j in
                   (("queries","requests"),("n","tested"),("hits","hits")))
            or any(a[k]!=c[k] for k in ("tested","hits","novel"))):
        raise ValueError("Unexpected secondary design")
    if ds=="qfo":
        p, = records("R810_parity",dataset=ds)
        if any(a[k]!=p[j] for k,j in (("targets","targets"),("requests","requests"),
                                       ("tested","proposals"),("hits","positive"))):
            raise ValueError("Not R810")


def scope():
    from collections import Counter
    from types import SimpleNamespace
    import numpy as np
    from common import REC,digest
    from screen_combine import cache
    t, = records("TRACE_inventory",dataset="qfo",experiment="R005")
    if digest(REC/"results/R005-qfo"/t["receipt"])!=t["sha256"]:
        raise ValueError("Changed R005")
    data = []
    for ep in ("VGNC","SwissTrees","TreeFam-A"):
        z = cache(SimpleNamespace(name="qfo"),"R005",ep)
        mask = z["positive"]&~z["eligible"]
        if np.any(mask & (~z["present"]|z["seq"]|z["final"])):
            raise ValueError("Unmatched label or impossible call")
        counts = Counter(zip(z["significant"][mask],z["would_pass"][mask]))
        for (hit,ever),n in sorted(counts.items()):
            data.append(dict(endpoint=ep,primary=int(hit),forced="unavailable" if ever else "weak",n=n))
    table(HERE/"R834b_scope.tsv",data)


def run():
    sources = dict(ob=("OrthoBench",),three=("Three Kingdoms",),qfo=("VGNC","SwissTrees","TreeFam-A"))
    channels, rooms = [], []
    total = 0
    for ds,endpoints in sources.items():
        design(ds)
        for mode,ep in product(("seq","phy"),endpoints):
            tag = dict(dataset=ds,mode=mode,endpoint=ep)
            pos = records("R833_positives",**tag)
            neg = records("R833_errors",**tag)
            total += len(pos)+len(neg)
            cmp, = records("R493_deltas",mode=mode,endpoint=ep)
            primary, = records("R649_stages",dataset=ds,endpoint=ep,block="search",stage="significant")
            links = records("R777_pairs",endpoint=ep) if ds=="qfo" and mode=="phy" else None
            excluded = records("R834b_scope",endpoint=ep)
            eligible, = records("R649_stages",dataset=ds,endpoint=ep,block="search",stage="eligible")
            if int(eligible["missing"])!=sum(int(r["n"]) for r in excluded):
                raise ValueError("Changed reference eligibility")
            flows,room = combine(pos,neg,cmp,primary,links,excluded)
            rooms.append(dict(**tag,**room))
            channels.extend(dict(**tag,**r) for r in flows)
    if total!=len(records("R833_positives"))+len(records("R833_errors")):
        raise ValueError("Unknown endpoints")
    table(HERE/"R834b_room.tsv",rooms)
    table(HERE/"R834b_channels.tsv",channels)


if __name__=="__main__":
    scope()
    run()
