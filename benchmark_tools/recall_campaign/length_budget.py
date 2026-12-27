"""R740. Descriptive upper bounds; labels select positives, not a predictor."""
from collections import defaultdict
from statistics import mean

from boundary_table import oracle,unit,N_UNITS
from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS
from recall_points import KINDS,SCOPES
from report import table
from validation_register import check,records


COLUMNS = ("index","scope","within","short","unequal","indirect")
AXES = ("none","short","unequal","either_length","indirect","either_or_indirect",
        "remaining","cross")
STRATUM = dict(short="short_min_lt150",unequal="length_ratio_lt0.5",indirect="indirect",cross="all")
RULES = ("peer_only","all_missed")


def subgroups(row):
    if row["within"]:
        return ()
    short,unequal,indirect = (row[k] for k in ("short","unequal","indirect"))
    length = short or unequal
    selected = ("cross","either_or_indirect" if length or indirect else "remaining")
    return selected+tuple(k for k,include in (("short",short),("unequal",unequal),
                          ("either_length",length),("indirect",indirect)) if include)


def parse(r):
    q = {k:int(r[k]) for k in (*COLUMNS,*KINDS) if k!="scope"}
    if (r["scope"] not in SCOPES or any(q[k] not in (0,1) for k in COLUMNS[2:])
            or q["index"]<0 or min(q[k] for k in KINDS)<0 or not sum(q[k] for k in KINDS)):
        raise ValueError("Invalid positive cube")
    return dict(**q,scope=r["scope"])


def subset(rows):
    values = {k:sum(v[k] for v in rows) for k in KINDS}
    true = values["both"]+values["oh_only"]
    total = sum(values.values())
    return dict(**values,n=total,control=sum(sum(v[k] for k in KINDS) for v in rows
                if v["scope"]=="control_hit"),recovery=true,peer=values["both"]+values["of_only"],
                missed=total-true)


def verify(e,rows,base):
    keyed(rows,*COLUMNS)
    if len(base)!=N_UNITS[e] or set(r["index"] for r in rows)!=set(range(len(base))):
        raise ValueError("Missing units")
    for i,ref in enumerate(base):
        block = [r for r in rows if r["index"]==i]
        all_ = subset(block)
        check(all_["recovery"],ref["tp"],"unit TP")
        check(all_["missed"],ref["fn"],"unit FN")
        available = subset([r for r in block if not r["within"] or e=="OrthoBench"])
        check(available["missed"],ref["all_eligible"],"eligible")
    earlier = keyed(records("R730_paths",endpoint=e),"scope")
    for scope in SCOPES:
        items = subset([v for v in rows if v["scope"]==scope])
        for k in KINDS:
            check(items[k],earlier[scope,][k],scope)
    census = keyed(records("R737_census",endpoint=e),"stratum","scope")
    for axis,tag in STRATUM.items():
        for group in ("all","cross"):
            items = subset([r for r in rows if (group=="all" or not r["within"])
                            and (axis=="cross" or r[axis])])
            for k in ("n","recovery","peer","control","oh_only","of_only"):
                check(items[k],census[tag,group][k],k)


def additions(group,rule,base):
    values = [dict(r,add=0) for r in base]
    for r in group:
        values[r["index"]]["add"] += r["of_only"]+(r["neither"] if rule=="all_missed" else 0)
    return values


def evaluate(e,rows,base):
    verify(e,rows,base)
    ref = oracle(e,base,"none")
    z, = records("R679_envelope",endpoint=e,layer="none",assumption="retain_f")
    for k,v in zip(("precision","recall","f1"),ref,strict=True):
        check(z[k],v,k)
    limits,detail = [],[]
    for axis in AXES:
        group = [v for v in rows if axis in subgroups(v)]
        data = subset(group)
        if axis=="unequal":
            for scope in SCOPES:
                block = [r for r in group if r["scope"]==scope]
                detail.append(dict(endpoint=e,scope=scope,**subset(block)))
        for rule in RULES:
            value = additions(group,rule,base)
            n = sum(v["add"] for v in value)
            check(n,data["of_only" if rule=="peer_only" else "missed"],"available")
            p,r,f = oracle(e,value,"add")
            if min(p-ref[0],r-ref[1],f-ref[2]) < -1e-12:
                raise ValueError("Score fell despite adding only positives")
            limits.append(dict(endpoint=e,axis=axis,rule=rule,**data,added=n,precision=p,
                          recall=r,f1=f,delta_precision=p-ref[0],delta_recall=r-ref[1],delta_f1=f-ref[2]))
    return limits,detail


def run():
    source = records("R739_cells")
    base = records("R678_units")
    if {r["endpoint"] for r in source}!=set(ENDPOINTS):
        raise ValueError("Incomplete references")
    limits,evidence,averages = [],[],[]
    for e in ENDPOINTS:
        units = {int(r["index"]):unit(r) for r in base if r["endpoint"]==e}
        values,table_ = evaluate(e,[parse(r) for r in source if r["endpoint"]==e],
                                 [units[i] for i in range(len(units))])
        limits.extend(values)
        evidence.extend(table_)
    grouped = defaultdict(list)
    for r in limits:
        grouped[r["axis"],r["rule"]].append(r)
    for (axis,rule),entries in grouped.items():
        if tuple(r["endpoint"] for r in entries)!=ENDPOINTS:
            raise ValueError("Different benchmark order or coverage")
        a = [r["f1"] for r in entries]
        d = [r["delta_f1"] for r in entries]
        averages.append(dict(axis=axis,rule=rule,five=mean(a),primary=mean(a[:3]),
              balanced=mean([a[0],mean(a[1:4]),a[-1]]),delta_five=mean(d),delta_primary=mean(d[:3]),
              delta_balanced=mean([d[0],mean(d[1:4]),d[-1]])))
    table(HERE/"R740_limits.tsv",limits)
    table(HERE/"R740_evidence.tsv",evidence)
    table(HERE/"R740_averages.tsv",averages)


if __name__=="__main__":
    run()
