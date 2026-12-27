"""R829. Compare independently read counts with the original eligible pair panels."""
from collections import defaultdict
from itertools import product
from math import isfinite

from common import HERE
from endpoint_tables import keyed
import panel
import raw_score as direct
from report import table
from validation_register import records


N = {"OrthoBench":70,"SwissTrees":18,"TreeFam-A":1,"Three Kingdoms":255,"VGNC":1,"YGOB":10250}
ELIGIBLE = ("OrthoBench","SwissTrees","Three Kingdoms")
KEY = ("configuration","arm","endpoint")


def errors(row, reference, limits=None):
    for field in direct.RAW:
        if int(row[field])!=float(reference[field]):
            raise ValueError("Different raw "+field)
    x = tuple(float(row[k]) for k in direct.RATES)
    y = tuple(float(reference[k]) for k in direct.RATES)
    old = tuple(float(a) for a in limits) if limits is not None else None
    if not all(isfinite(v) and 0<=v<=1 for v in (*x,*y,*(old or ()))):
        raise ValueError("Invalid metric")
    maximum = max(abs(a-b) for a,b in zip(x,y,strict=True))
    delta = max(abs(a-b) for a,b in zip(x,old,strict=True)) if old else None
    if maximum>1e-12 or (delta is not None and delta>1e-11):
        raise ValueError("Different reported metric")
    return maximum,delta


def check_unit(endpoint,data,record):
    n = N[endpoint]
    rows = sorted(data,key=lambda x:int(x["index"]))
    if len(rows)!=n or [int(r["index"]) for r in rows]!=list(range(n)):
        raise ValueError("Incomplete family panel")
    if direct.sufficient([[r[k] for k in (*direct.RAW,"weight")] for r in rows])!=record["counts_sha"]:
        raise ValueError("Family counts or weights differ")
    return n


def populations(items):
    expected = dict(VGNC=(1,23934,None),SwissTrees=(18,4316,6449),**{"TreeFam-A":(1,43542,35778)})
    labels = keyed(items,"endpoint","unit")
    if len(labels)!=20:
        raise ValueError("Unexpected label inventory")
    for end,counts in expected.items():
        group = [r for (e,_),r in labels.items() if e==end]
        neg = None if end=="VGNC" else sum(int(r["negative"]) for r in group)
        if (len(group),sum(int(r["positive"]) for r in group),neg)!=counts:
            raise ValueError("Different reference totals")
    return expected


def compare(data,prior,external,units,products,expected):
    for (config,arm,end),row in sorted(data.items()):
        ds = row["study"]
        if row["dataset"]!=ds or int(row["units"])!=N[end]:
            raise ValueError("Different study or unit count")
        if end in expected:
            if (ds!="qfo" or int(row["tp"])+int(row["fn"])!=expected[end][1]
                    or (end!="VGNC" and int(row["fp"])>expected[end][2])):
                raise ValueError("Incorrect label denominator")
        elif direct.STUDIES[ds]!=end:
            raise ValueError("Wrong cohort")
        old = prior[config,arm,end]
        limits = None
        if arm=="external":
            limits = external[config][end]
            if old["source"]!=row["prediction"]:
                raise ValueError("Different comparator file")
            for k in ("groups","overlap","assigned","pairs"):
                if old[k]!="NA" and old[k]!=row[k]:
                    raise ValueError("Inventory disagrees: "+k)
        else:
            p = products[ds,direct.OURS[config],arm]
            field = "pairs" if ds=="qfo" and direct.OURS[config]=="phy" else "membership"
            if row["prediction"]!=p[field]:
                raise ValueError("Different OrthoHMM2 prediction")
            if field=="membership" and (row["assigned"]!=p["genes"] or row["groups"]!=p["groups"]
                                        or row["overlap"]!="0"):
                raise ValueError("Not the frozen partition")
        if row["inputs"]!=products[ds,"seq","control"]["input_sha"]:
            raise ValueError("Different proteomes")
        inventory = {r["source"]:r["sha256"] for r in records("R826_sources",study=ds)}
        if row["references"]!=direct.cli.stamp(inventory):
            raise ValueError("Different reference inventory")
        diff,delta = errors(row,old,limits)
        checked = 0
        if end in ELIGIBLE:
            checked = check_unit(end,units[config,arm,end],row)
        yield dict(study=ds,configuration=config,arm=arm,endpoint=end,prediction=row["prediction"],
                   raw_equal=True,verified_units=checked,rate_discrepancy=diff,archived_discrepancy=delta)


def readback():
    prior = keyed(records("R668_scores"),*KEY)
    for r in records("R158_scores"):
        config = "OrthoHMM2-"+r["mode"].title()
        prior[config,r["arm"],"YGOB"] = r
    external = panel.load()
    units = defaultdict(list)
    for arm,source in (("control","R694b_units"),("recovery","R668_units")):
        for row in records(source):
            k = row["configuration"]
            units[k,arm if k in direct.OURS else "external",row["endpoint"]].append(row)
    p = keyed(records("R696_products"),"dataset","mode","arm")
    return prior,external,units,p,populations(records("R828_labels"))


def run():
    data = keyed(records("R827_scores"),*KEY)
    prior,external,units,products,labels = readback()
    others = set(external)-direct.OURS.keys()
    total = set(product(others,("external",),panel.ENDPOINTS))
    total.update(product(direct.OURS,direct.cli.ARMS,N))
    if len(total)!=64 or set(data)!=total or set(prior)!=total:
        raise ValueError("Missing or unexpected method endpoint")
    result = list(compare(data,prior,external,units,products,labels))
    if sum(r["verified_units"] for r in result)!=4116:
        raise ValueError("Missing label checks")
    table(HERE/"R829_check.tsv",result)
