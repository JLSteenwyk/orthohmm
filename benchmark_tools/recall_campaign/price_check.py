"""R908. Independent standard-library check of R907 against all complete archived inputs."""
from collections import defaultdict
from csv import DictWriter
from itertools import product
from statistics import mean

from screen_collisions import read, ROOT, METRICS, ALL


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def collect():
    profiles = defaultdict(dict)
    metadata = list(read("R645_sources"))
    require(len({r["screen"] for r in metadata}) == len(metadata) == 147, "sources")
    for r in metadata:
        if r["scope"] == "qfo_conditional":
            continue
        screen = r["screen"]
        size = 0
        for row in read(screen+"_scores", r["scores_sha"]):
            item = (screen, row["experiment"])
            block = profiles[row["mode"]].setdefault(item,{})
            ep = row["endpoint"]
            require(ep in ALL and ep not in block, (screen, ep))
            p, a, f = (float(row[k]) for k in METRICS)
            require(0<=p<=1 and 0<=a<=1 and abs(f-(2*p*a/(p+a) if p+a else 0))<1e-11, item)
            block[ep] = (p, a, f)
            size += 1
        require(size==5*int(r["arms"]),screen)
    require({k:len(z) for k,z in profiles.items()}=={"phy":8554,"seq":1969},"counts")
    return profiles


def coordinates(items, goal):
    # A point is on the boundary exactly when its cost is necessary
    # to attain its value, and there is no improvement at equal cost.
    cheapest = {}
    for k, v in items.items():
        score = v[goal]
        if score not in cheapest or v["cost"]<cheapest[score]:
            cheapest[score] = v["cost"]
    record = float("inf")
    frontier = {}
    for y in sorted(cheapest,reverse=True):
        if cheapest[y]<record:
            record = cheapest[y]
            frontier[record,y] = set()
    for k,v in items.items():
        row = frontier.get((v["cost"],v[goal]))
        if row is not None:
            row.add(k)
    return frontier


def lookup(table, keys):
    found = {}
    for r in read("R907_"+table):
        tag = tuple(r[k] for k in keys.split())
        require(tag not in found, (table, tag))
        found[tag] = r
    return found


def same(row, **fields):
    for k, value in fields.items():
        require(row[k]=="NA" if value is None else float(row[k])==value, (k, row[k], value))


def vector_count(pool):
    return len({v["pairs"] for v in pool.values()})


def run():
    key = "mode reference keep_f1 outcome"
    frontiers = lookup("frontiers",key+" cost")
    leaders = lookup("leaders",key+" cost screen rule")
    omissions = lookup("omissions",key+" cost_limit omitted")
    summaries = lookup("summary",key+" cost_limit")
    controls = {(r["experiment"], r["mode"], r["benchmark"]): tuple(float(r[k]) for k in METRICS)
                for r in read("BENCHMARK_SUMMARY")}
    earlier = {(r["mode"], r["filter"]):r for r in read("R646_limits") if r["scope"]=="all_complete"}
    masked = list(read("R807_collisions"))
    checked = []
    data = collect()
    for mode, extra in product(("seq","phy"),("initial","all")):
        name = "OrthoHMM2-"+mode.title()
        refs = ["historical","R002"] + (["R134-supported"] if extra=="all" else [])
        comparison = {e: [v[2] for (k,a,b), v in controls.items() if k=="R138" and b==e and a!=name]
                      for e in ALL}
        require(all(len(v)==9 for v in comparison.values()),"comparator panel")
        screens = {s for s,_ in data[mode]}
        inputs = {}
        for tag, values in data[mode].items():
            deficits = {e:max(controls[r,name,e][0]-values[e][0] for r in refs) for e in ALL}
            worst = min(values[e][2]-controls[r,name,e][2] for e in ALL for r in refs)
            cost = max(0., max(deficits.values()))
            rank = mean(1+sum((other>w)+.5*(other==w) for other in comparison[e])
                        for e,(_,_,w) in values.items())
            inputs[tag] = dict(mean_rank=rank, cost=cost, min_df=worst,
                               limiting=";".join(e for e in ALL if deficits[e]==cost) if cost else "none",
                               mean_P=mean(v[0] for v in values.values()), mean_R=mean(v[1] for v in values.values()),
                               mean_F1=mean(v[2] for v in values.values()), pairs=tuple(values[e][:2] for e in ALL))
        for f, goal in product(("0","1"), ("mean_F1","mean_R")):
            tag = mode,extra,f,goal
            items = {k:v for k,v in inputs.items() if f=="0" or v["min_df"]>=0}
            points = coordinates(items,goal)
            for (x,y), hits in points.items():
                loc = (*tag,str(x))
                row = frontiers.pop(loc)
                same(row,score=y,tied=len(hits),screens=len({s for s,_ in hits}),
                     vectors=vector_count({k:items[k] for k in hits}))
                for k in hits:
                    w = leaders.pop((*loc,*k))
                    observed = {e+"_"+m:v for e,stats in data[mode][k].items()
                                for m,v in zip(METRICS,stats)}
                    metrics = {a:items[k][a] for a in ("mean_P","mean_R","mean_F1","mean_rank","min_df")}
                    same(w, score=y, **metrics, **observed)
            for cap in ("zero","open"):
                pool = {k:v for k,v in items.items() if cap=="open" or v["cost"]==0.}
                dest = (*tag,cap)
                best = max(v[goal] for v in pool.values())
                winners = [v for v in pool.values() if v[goal]==best]
                cost = min(v["cost"] for v in winners)
                observed = []
                for screen in sorted(screens):
                    other = max((v[goal] for (s,_),v in pool.items() if s!=screen),default=None)
                    same(omissions.pop((*dest,screen)),best_without=other)
                    if other is not None:
                        observed.append(other)
                n = vector_count(pool)
                row = summaries.pop(dest)
                same(row,entries=len(pool), profiles=n, active_screens=len({s for s,_ in pool}),
                     screens=len(screens), best=best, ties=len(winners), lowest_cost_at_best=cost,
                     available_omissions=len(observed), omit_low=min(observed,default=None),
                     omit_high=max(observed,default=None), affected=sum(y<best for y in observed))
                check = "NA"
                if cap=="open" and f=="0":
                    check = "any"
                if cap=="zero" and f=="1":
                    check = extra+"_point"
                    old = [r for r in masked if r["gate"]==check and r["mode"]==mode]
                    require(len(old)==7 and all(int(r["pass_all"])==n for r in old), "restored")
                if check!="NA":
                    old = earlier[mode,check]
                    same(old,rows=len(pool),vectors=n,max_mean_f1=max(v["mean_F1"] for v in pool.values()),
                         best_rank=min(v["mean_rank"] for v in pool.values()))
                limiting = sorted({v["limiting"] for v in winners if v["cost"]==cost})
                checked.append(dict(mode=mode, reference=extra, keep_f1=f, outcome=goal, cost_limit=cap,
                                    entries=len(pool), profiles=n, optimum=best, minimum_cost=cost,
                                    limiting="|".join(limiting), omissions=len(observed),
                                    frontier_coordinates=len(points), comparison=check))
    require(not (summaries or frontiers or leaders or omissions),"unused rows")
    table(ROOT/"R908_checks.tsv",checked)


def table(path, checked):
    with path.open("w") as f:
        w = DictWriter(f,list(checked[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(checked)


if __name__=="__main__":
    run()
