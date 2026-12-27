"""R774. Identify the composition terms in two successive functional contrasts."""
from collections import Counter,defaultdict
from itertools import combinations,product
from math import fsum,isfinite

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check,records


ARMS = ("original","expanded","recovery")
M = ("GO","EC","FAS")
NAMES = dict(zip(ARMS,("original_phy","expanded_phy","phy_recovery")))
NATIVE = ("none","native_high","native_medium")
CATEGORIES = (("none","within","outside"),NATIVE,NATIVE+("hmm_complement","hmm_island"))
KEY = (*ARMS,"directions")


def union_counts():
    data = keyed(records("R773_union"),*KEY)
    expected = Counter()
    totals = Counter()
    for (a,b,c,d),r in data.items():
        count = int(r["submitted"])
        if (count<=0 or d not in ("0","1","2") or
                any(x not in choices for x,choices in zip((a,b,c),CATEGORIES))
                or (b!="none" and c.startswith("hmm_")) or a==b==c=="none"):
            raise ValueError("Invalid submission stratum")
        if b!="none" or c!="none":
            expected[b,c,d] += count
        for arm in ARMS:
            if r[arm]!="none":
                totals[arm] += count
        if a=="outside":
            totals["outside"] += count
    for ep in ("VGNC","SwissTrees","TreeFam-A"):
        base = records("R700_bins",endpoint=ep)
        observed = keyed(base,"before","after","directions")
        if not base or {k:int(v["predicted"]) for k,v in observed.items()}!=expected:
            raise ValueError("Incorrect change in reported Phy calls")
    for x,y in zip(ARMS,ARMS[1:]):
        ref = records("R762_calls",dataset="qfo",before=NAMES[x],after=NAMES[y])
        same = sum(int(r["submitted"]) for r in data.values() if r[x]!="none" and r[y]!="none")
        if any(sum(int(r[k]) for r in ref)!=amount for k,amount in
               (("common",same),("lost",totals[x]-same),("added",totals[y]-same))):
            raise ValueError("Incorrect cross-submission totals")
    return data,totals


def scores(totals):
    data = keyed(records("R773_scores"),"arm","metric")
    if set(data)!=set(product(ARMS,M)):
        raise ValueError("Missing assessment")
    mapping, = records("R747b_pairs")
    for (arm,measure),row in data.items():
        if (int(row["submitted"])!=totals[arm] or row["genes_sha"]!=mapping["names"]
                or not 0<int(row["n"])<=totals[arm] or
                not abs(float(row["mean"])-float(row["score"]))<=5.051e-7):
            raise ValueError("Incorrect scoring population")
        if arm=="original":
            for rec in records("R747_native"):
                if (row["pair_sha"]!=mapping["packed"] or row["assessment"]!=rec["assessment"]
                        or totals["outside"]!=int(rec["outside_roots"])):
                    raise ValueError("Unbound assessment")
        else:
            old, = records("R175_composition",metric=measure,arm="candidate" if arm=="recovery"
                           else "control",mode="phy")
            if any(row[k]!=old[k] for k in ("submitted","score","pair_sha","assessment","raw_sha256")):
                raise ValueError("Incorrect raw sample")
            check(row["mean"],old["raw_mean"],measure)
    return data


def sample(rows,data,arms,shared,metric):
    grouped = defaultdict(dict)
    cells = keyed(rows,*KEY,"mask","arm")
    seen = Counter()
    for key,r in cells.items():
        label,mask,owner = key[:-2],int(key[-2]),key[-1]
        value,n = float(r["total"]),int(r["n"])
        if (owner not in ARMS or label not in data or mask not in range(1,8) or
                not 0<n<=int(data[label]["submitted"]) or not isfinite(value)):
            raise ValueError("Invalid scored subgroup")
        grouped[label,mask][owner] = (n,value)
    pairs = Counter()
    for (label,mask),entries in grouped.items():
        members = [a for i,a in enumerate(ARMS) if mask & (1<<i)]
        if (set(members)!=set(entries) or len({n for n,v in entries.values()})!=1
                or any(data[label][a]=="none" for a in members)):
            raise ValueError("Missing or unsubmitted scores")
        n,total = entries[members[0]]
        seen[label] += n
        if seen[label]>int(data[label]["submitted"]):
            raise ValueError("More scored than submitted")
        for a,b in combinations(members,2):
            pairs[a,b] += n
            check(total/n,entries[b][1]/n,"mean of shared scores")
        if metric!="FAS" and members!=[a for a in ARMS if data[label][a]!="none"]:
            raise ValueError("Changed deterministic subset")
    for a,b in combinations(ARMS,2):
        ref = shared[metric,a,b]
        if pairs[a,b]!=int(ref["both"]) or int(ref["changed"]):
            raise ValueError("Shared scores differ or counts do not add up")
    for arm in ARMS:
        count,total = tally(rows,arm)
        if count!=int(arms[arm,metric]["n"]):
            raise ValueError("Wrong sample size")
        check(total/count,arms[arm,metric]["mean"],"reconstructed raw mean")


def tally(rows,arm):
    part = [r for r in rows if r["arm"]==arm]
    return sum(int(r["n"]) for r in part),fsum(float(r["total"]) for r in part)


def terms(data,rows,arm,other,sign):
    kept,total = tally([r for r in rows if r[other]!="none"],arm)
    size,_ = tally(rows,arm)
    if not 0<kept<=size:
        raise ValueError("No retained sample")
    mean = total/kept
    channels = Counter()
    for r in data.values():
        if r[other]=="none" and r[arm]!="none":
            channels[r[arm],r["directions"]] += int(r["submitted"])
    detail = []
    for (source,d),submitted in sorted(channels.items()):
        n,value = tally([r for r in rows if r[other]=="none" and
                         r[arm]==source and r["directions"]==d],arm)
        detail.append(dict(change="added" if sign==1 else "lost",source=source,directions=d,
                     submitted=submitted,scored=n,fraction=n/submitted,mean=value/n if n else None,
                     contribution=sign*(value-n*mean)/size))
    if sum(r["scored"] for r in detail)!=size-kept:
        raise ValueError("Unclassified score")
    return mean,kept,detail


def run():
    data,totals = union_counts()
    profile = scores(totals)
    shared = keyed(records("R773_common"),"metric","before","after")
    rows = records("R773_cells")
    if ({r["metric"] for r in rows}!=set(M) or len(shared)!=9):
        raise ValueError("Missing metric")
    transitions,channels = [],[]
    for metric in M:
        cells = [r for r in rows if r["metric"]==metric]
        sample(cells,data,profile,shared,metric)
        for a,b in zip(ARMS,ARMS[1:]):
            meta = dict(metric=metric,before=a,after=b)
            u,n,loss = terms(data,cells,a,b,-1)
            v,m,gain = terms(data,cells,b,a,1)
            left,right = profile[a,metric],profile[b,metric]
            raw = float(right["mean"])-float(left["mean"])
            common = int(shared[metric,a,b]["both"])
            parts = dict(removed_component=fsum(r["contribution"] for r in loss),
                         added_component=fsum(r["contribution"] for r in gain),
                         retained_sample_component=v-u)
            check(fsum(parts.values()),raw,"composition")
            if b=="recovery":
                prior, = records("R721_functional",mode="phy",metric=metric)
                for k,value in dict(parts,raw_delta=raw,common_n=common).items():
                    check(value,prior[k],k)
            transitions.append(dict(**meta,score_before=left["score"],score_after=right["score"],
                   delta=float(right["score"])-float(left["score"]),raw_delta=raw,
                   sample_before=left["n"],sample_after=right["n"],common=common,
                   retained_before=n,retained_after=m,retained_mean_before=u,retained_mean_after=v,**parts))
            channels.extend(dict(**meta,**r) for r in loss+gain)
    table(HERE/"R774_transitions.tsv",transitions)
    table(HERE/"R774_channels.tsv",channels)


if __name__=="__main__":
    run()
