"""R954. Exact count limits on accepting complete components across the three QfO references."""
from collections import Counter
from types import SimpleNamespace

import numpy as np

from bridge_check import rates
from bridge_panel import anchor,by_unit,panel,PHY,QFO,RATES
from common import HERE
from endpoint_tables import keyed,values
from report import table
from scores import flatten
from split_limit import N
from validation_register import records


ORDER = tuple(a+"_"+r for a in ("any","span") for r in ("direct","clear","one","quartet"))
UNITS = tuple((ep,j) for ep in QFO for j in range(N[ep]))
BASE = "vacant"
CAP = 250000


def cells(rows):
    seen = set()
    masks,owners = {},{}
    for row in rows:
        i,u,m = (int(row[k]) for k in ("component","owner","mask"))
        key = row["endpoint"],int(row["unit"])
        counts = int(row["tp"]),int(row["fp"])
        if (key not in UNITS or (i,key) in seen or m!=masks.setdefault(i,m)
                or u!=owners.setdefault(i,u) or min(i,u,*counts)<0 or not sum(counts)):
            raise ValueError("Invalid component attribution")
        seen.add((i,key))
    codes = {i:j for j,i in enumerate(sorted(masks))}
    components = np.zeros((len(codes),len(UNITS),2),np.int64)
    for row in rows:
        key = row["endpoint"],int(row["unit"])
        components[codes[int(row["component"])],UNITS.index(key)] = int(row["tp"]),int(row["fp"])
    mask = np.array([masks[i] for i in codes],np.int64)
    groups,idx = np.unique([owners[i] for i in codes],return_inverse=True)
    combined = np.zeros((len(groups),len(UNITS),2),np.int64)
    np.add.at(combined,idx.reshape(-1),components)
    return mask,components,combined


def populations(raw):
    population = {}
    for r in raw:
        m = int(r["mask"])
        cell = population.setdefault(m,{})
        ep = r["endpoint"]
        a,b,c,d,e = (int(r[k]) for k in ("additions","components","assessed","scored","unassessed"))
        low,high = m%16,m//16
        if (ep not in QFO or ep in cell or low not in (0,1,3,7,15) or high not in (0,1,3,7,15)
                or high>low or not 0<b<=a or not 0<=d<=c<=a or d+e!=a):
            raise ValueError("Unexpected support or exposure")
        cell[ep] = d
        if cell.setdefault("size",(a,b,c))!=(a,b,c):
            raise ValueError("Different packet counts")
    for cell in population.values():
        if set(cell)!={*QFO,"size"} or cell["size"][2]>sum(cell[ep] for ep in QFO):
            raise ValueError("Incomplete coverage")
    return population


def data():
    labels = records("R953_labels")
    mask,comp,group = cells(labels)
    freq = Counter(mask.tolist())
    total = populations(records("R953_summary"))
    start = keyed(records("R938_audit"),"rule")[BASE,]
    before = keyed(records("R938_units"),"rule","endpoint","unit")
    audit = keyed(records("R953_audit"),"rule")
    outcomes = keyed(records("R953_scores"),"rule","endpoint")
    unit = keyed(records("R953_units"),"rule","endpoint","unit")
    if (len(outcomes)!=24 or len(audit)!=8 or len(unit)!=160
            or any(i not in total or n>total[i]["size"][1] for i,n in freq.items())):
        raise ValueError("Insufficient component accounting")
    panels = list(ORDER)+[BASE]
    previous = keyed(records("R938_scores",rule=BASE),"rule","endpoint")
    observed = np.concatenate([by_unit(before,BASE,ep,"old_",N[ep]) for ep in QFO])
    for bit,key in enumerate(panels):
        full = key==BASE
        rows = before if full else unit
        summary = previous if full else outcomes
        state = start if full else audit[key,]
        select = [v for m,v in total.items() if full or m & (1<<bit)]
        count = sum(v["size"][0] for v in select)
        packets = sum(v["size"][1] for v in select)
        delta = comp.sum(0) if full else comp[(mask & (1<<bit))!=0].sum(0)
        if (count!=int(state["added"]) or
                (not full and (int(state["components"])!=packets or int(state["incompatible"])
                  or int(state["checked"])!=count or state["before"]!=start["additions"]
                  or int(state["packets"])!=sum(v["size"][1] for v in total.values())))):
            raise ValueError("Unaccounted membership")
        actual = observed.copy()
        actual[:,:2] += delta
        actual[:,2] -= delta[:,0]
        for ep,ix in slices():
            detail = summary[key,ep]
            expected = sum(v[ep] for v in select)
            if (expected!=int(detail["added_scored_keys"]) or count-expected!=int(detail["added_unscored"])
                    or expected>delta[ix].sum() or not np.array_equal(
                       actual[ix],by_unit(rows,key,ep,"",N[ep])) or not np.array_equal(
                       observed[ix],by_unit(rows,key,ep,"old_",N[ep])) or values(detail)!=calc(ep,actual[ix])):
                raise ValueError("Different predictions or scoring units")
    return observed,comp,group


def slices():
    for ep in QFO:
        first = UNITS.index((ep,0))
        yield ep,slice(first,first+N[ep])


def calc(ep,arr):
    x = flatten(SimpleNamespace(name=ep,macro=ep!="VGNC"),arr)
    if x!=rates(ep,arr.tolist()):
        raise ValueError("Disagreement with rational calculation")
    return x


def eligibility(old,contributions):
    if (old.shape!=(20,3) or contributions.shape[1:]!=(20,2) or min(old.min(),contributions.min())<0
            or np.any(contributions.sum(0)[:,0]>old[:,2]) or np.any(contributions[:,1:-1,1])):
        raise ValueError("Bounds need nonnegative increments and no new Swiss errors")
    t,f,_ = map(int,old[0])
    available = int(contributions[:,0,0].sum())
    if available*f>=t or (t+available)/(t+available+f+1)>=t/(t+f):
        raise ValueError("VGNC could admit an additional false positive")
    clean = ~np.any(contributions[:,:,1],axis=1)
    varies = (~clean)&(contributions[:,0,1]==0)&(contributions[:,:,0].sum(1)>0)
    return contributions[clean].sum(0),contributions[varies]


def reachable(offers):
    # Index by TP in all units except TreeFam-A, then pooled FP.
    # At equal index, more pooled positives dominate for all objectives.
    pool = {(0,)*20:0}
    for offer in offers:
        delta = (*offer[:-1,0].tolist(),int(offer[-1,1]))
        value = int(offer[-1,0])
        next_pool = pool.copy()
        for key,count in pool.items():
            new = tuple(x+y for x,y in zip(key,delta,strict=True))
            next_pool[new] = max(next_pool.get(new,-1),count+value)
        if len(next_pool)>CAP:
            raise ValueError("Count grid exceeds capacity")
        pool = next_pool
    return pool


def reverse(offers):
    # Alternate representation: an exact set of pooled TP totals per
    # cumulative signature. Reverse component order and keep all TP states.
    from collections import defaultdict
    visits = {((0,)*19,0):1}
    for row in offers[::-1]:
        if row[-1,0]>100000:
            raise ValueError("Bit vector exceeds the design")
        future = defaultdict(int)
        for (old,fp),bits in visits.items():
            new = tuple((np.asarray(old)+row[:-1,0]).tolist())
            future[old,fp] |= bits
            future[new,fp+int(row[-1,1])] |= bits<<int(row[-1,0])
        if len(future)>CAP:
            raise ValueError("Reverse count grid exceeds capacity")
        visits = future
    return {(*k,f):v.bit_length()-1 for (k,f),v in visits.items()}


def scores(old,change):
    new = old.copy()
    new[:,:2] += change
    new[:,2] -= change[:,0]
    return {ep:calc(ep,new[ix]) for ep,ix in slices()}


def optimum(old,components):
    clean,mixed = eligibility(old,components)
    table = reachable(mixed)
    if table!=reverse(mixed):
        raise ValueError("Different opportunity sets")
    original = scores(old,clean*0)
    feasible,best = 0,-1.
    ties = []
    for key,tf in sorted(table.items()):
        gain = clean.copy()
        gain[:-1,0]+=key[:-1]
        gain[-1] += tf,key[-1]
        axes = scores(old,gain)
        if any(axes[ep][j]<original[ep][j] for ep in QFO for j in (0,2)):
            continue
        feasible+=1
        objective = sum(axes[ep][2] for ep in QFO)
        if objective>best:
            best = objective
            ties = []
        if objective==best:
            ties.append(gain)
    if not feasible:
        raise ValueError("Expected at least the clean option")
    return clean,ties[0],dict(states=len(table),passing=feasible,tied=len(ties),optional=len(mixed))


def exposure(name,parts):
    bad = np.any(parts[:,:,1],axis=1)
    good = np.any(parts[:,:,0],axis=1)
    for ep,ix in slices():
        cells = parts[:,ix].sum(axis=1)
        for group,mask in (("clean",~bad),("mixed",bad & good),("errors_only",~good)):
            tp,fp = cells[mask].sum(axis=0)
            yield dict(scope=name,endpoint=ep,category=group,components=int(mask.sum()),
                       labeled_here=int(np.any(cells[mask],axis=1).sum()),tp=tp,fp=fp)


def results():
    old,comp,group = data()
    initial = scores(old,comp.sum(0)*0)
    if initial!={k:anchor("R138")[PHY][k] for k in QFO}:
        raise ValueError("Wrong origin")
    details,exposures,meta = [],[],{}
    observed = comp.sum(0)
    perfect = observed.copy()
    perfect[:,1] = 0
    candidates = {"all":observed,"perfect_pairs":perfect}
    for scope,parts in (("pairs",comp),("groups",group)):
        clean,choice,receipt = optimum(old,parts)
        candidates[scope+"_clean"] = clean
        candidates[scope+"_limit"] = choice
        meta[scope+"_limit"] = receipt
        exposures.extend(exposure(scope,parts))
    for label,gain in candidates.items():
        axes = scores(old,gain)
        for ep in QFO:
            details.append(dict(rule=label,kind="diagnostic",endpoint=ep,**dict(zip(RATES,axes[ep]))))
    summary = []
    for row in panel(details,order=tuple(candidates),kinds=("diagnostic",),primary="all"):
        label = row["rule"]
        row.update(meta.get(label,{}))
        for ep,ix in slices():
            row[ep+"_tp"],row[ep+"_fp"] = candidates[label][ix].sum(0)
        if row["primary"] or row["eligible"] or (label!="all" and not row["no_loss"]):
            raise ValueError("Ineligible diagnostic")
        summary.append(row)
    gains = {r["rule"]:r["delta_mean"] for r in summary}
    if not (gains["groups_clean"]<=gains["pairs_clean"]<=gains["pairs_limit"]<=gains["perfect_pairs"]
            and gains["groups_clean"]<=gains["groups_limit"]<=gains["pairs_limit"]):
        raise ValueError("Contradictory limits")
    return summary,exposures


def run():
    for name,content in zip(("limits","exposure"),results(),strict=True):
        table(HERE/("R954_"+name+".tsv"),content)


if __name__=="__main__":
    run()
