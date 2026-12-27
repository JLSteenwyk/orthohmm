"""R840. Label-informed direct-only limits, never predictions or selection scores."""
from statistics import mean

from boundary_table import N_UNITS, oracle
from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS
from report import table
from validation_register import check, records, M, MODES


LEVELS = ("none","one_slot","all_open","all_members","plus_singletons","all_passing")
COUNTS = ("tp","fp","fn")
KEYS = ("index",*COUNTS,"divisor","slots","two_way","cover_pairs","cover_slots",
        "all_eligible","existing",*LEVELS[1:])


def parse(item):
    d = {k:int(item[k]) for k in KEYS}
    if (min(d.values())<0 or d["divisor"]<1 or d["divisor"]!=1 and item["endpoint"]!="OrthoBench"
            or not d["cover_pairs"]+d["cover_slots"]==d["one_slot"]<=d["slots"]<=d["all_open"]+d["two_way"]
            or max(d["cover_pairs"],d["two_way"],d["one_slot"])>d["all_open"]
            or d["cover_slots"]>d["slots"] or not d["all_open"]<=d["all_members"]<=d["plus_singletons"]
            <=d["all_passing"]<=d["all_eligible"]-d["existing"] or d["all_eligible"]>d["fn"]
            or bool(d["one_slot"])!=bool(d["all_open"])):
        raise ValueError("Invalid direct-hit capacity")
    return dict(d,none=0)


def validate(mode,ep,configuration,items,observed,room):
    data = sorted((parse(r) for r in items),key=lambda r:r["index"])
    if [d["index"] for d in data]!=list(range(N_UNITS[ep])):
        raise ValueError("Incomplete unit inventory")
    for k in COUNTS:
        check(sum(d[k] for d in data),observed[k],k)
    for k,value in (("existing",int(room["primary"])+int(room["supplement_only"])),
                    ("all_eligible",int(room["fn"])-int(room["within_species"])),
                    ("all_open",room["available"])):
        check(sum(d[k] for d in data),value,k)
    if mode=="phy":
        others = keyed(records("R678_units",endpoint=ep),"index")
        for d in data:
            for k in (*COUNTS,"divisor","all_eligible"):
                check(d[k],others[str(d["index"]),][k],k)
    if ep in ("OrthoBench","SwissTrees"):
        detailed = keyed(records("R668_units",endpoint=ep,configuration=configuration),"index")
        for d in data:
            r = detailed[str(d["index"]),]
            for k in COUNTS:
                check(d[k],r[k],k)
            check(1/d["divisor"],r["weight"],"weight")
    for key,v in zip(M,oracle(ep,data,"none"),strict=True):
        check(observed[key],v,key)
    return data


def bounds(ep,data):
    f0 = oracle(ep,data,"none")[2]
    for include in (0,1):
        prev = f0
        for name in LEVELS:
            pts = [dict(d,add=d[name]+include*d["existing"]) for d in data]
            p,r,f = oracle(ep,pts,"add")
            if f+1e-14<prev:
                raise ValueError("Nonmonotone bound")
            prev = f
            yield dict(endpoint=ep,existing=include,layer=name,tp_added=sum(d["add"] for d in pts),
                       precision=p,recall=r,f1=f,delta_f1=f-f0)


def result():
    items = records("R839_units")
    if len(items)!=2*sum(N_UNITS.values()):
        raise ValueError("Incomplete study")
    seen = keyed(records("R668_scores",arm="recovery"),"configuration","endpoint")
    room = keyed(records("R834b_room"),"mode","endpoint")
    cells,means = [],[]
    for mode in MODES:
        configuration = "OrthoHMM2-"+mode.capitalize()
        for ep in ENDPOINTS:
            unit = validate(mode,ep,configuration,[r for r in items if r["mode"]==mode and r["endpoint"]==ep],
                            seen[configuration,ep],room[mode,ep])
            cells.extend(dict(mode=mode,**r) for r in bounds(ep,unit))
        for include in (0,1):
            for name in LEVELS:
                v = [r for r in cells if r["mode"]==mode and r["existing"]==include and r["layer"]==name]
                if [r["endpoint"] for r in v]!=list(ENDPOINTS):
                    raise ValueError("Missing endpoints")
                f = [r["f1"] for r in v]
                means.append(dict(mode=mode,existing=include,layer=name,five=mean(f),
                                  primary=mean(f[:3]),balanced=mean([f[0],mean(f[1:4]),f[4]]),
                                  delta=mean(r["delta_f1"] for r in v)))
    return cells,means


def run():
    cells,means = result()
    table(HERE/"R840_limits.tsv",cells)
    table(HERE/"R840_summary.tsv",means)


if __name__=="__main__":
    run()
