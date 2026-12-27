"""R887. Does the level of the membership table matter on the matched data?"""
from math import isclose

from common import HERE
from endpoint_tables import keyed
from product_effects import ARMS
from raw_compare import N
from raw_score import STUDIES, sufficient, summary
from report import table
from validation_register import M,records


def check_units(earlier,later):
    if len(earlier)!=len(later):
        raise ValueError("Different units")
    for (a,b,c,w),(d,e,f,z) in zip(earlier,later,strict=True):
        if a+c!=d+f or w!=z or d>a or e>b:
            raise ValueError("Not a refinement")
    return sum(a!=b for a,b in zip(earlier,later,strict=True))


def counts(data,endpoint,key):
    n = N[endpoint]
    rows = keyed((r for r in data if r["product"]==key),"unit")
    if len(rows)!=n:
        raise ValueError("Wrong number of units")
    return [tuple(float(rows[str(i),][c]) for c in ("tp","fp","fn","weight")) for i in range(n)]


def result(inv,endpoint,data):
    arm,ds = inv["arm"],inv["dataset"]
    if len(data)!=2*N[endpoint] or any(r["dataset"]!=ds for r in data):
        raise ValueError("Wrong study")
    early,late = (counts(data,endpoint,k) for k in ("reported","root"))
    affected = check_units(early,late)
    if arm!="external" and (affected or int(inv["affected"]) or int(inv["padding"])):
        raise ValueError("Changed OrthoHMM2 HOGs")
    if ds=="qfo":
        ref, = records("R883_scores",endpoint=endpoint,arm=arm,product="groups")
        source, = records("R882_inventory",arm=arm)
        if inv["membership"]!=source["groups"]:
            raise ValueError("Changed QfO memberships")
        if arm=="external":
            expected, = records("R883_scores",endpoint=endpoint,arm=arm,product="native")
            if (int(expected["pairs"])!=int(inv["native"]) or
                    not 0<=int(inv["selected_outside"])<=int(inv["outside"])<=int(inv["native"]) or
                    any(not 0<=int(inv[endpoint+"_"+k])<=min(int(expected[k]),int(inv["selected_outside"]))
                        for k in ("tp","fp"))):
                raise ValueError("Inconsistent native pairs")
    else:
        ref, = records("R827_scores",endpoint=endpoint,arm=arm,configuration=ARMS[arm]+"-Phy")
        if int(inv["official_groups"])!=int(ref["groups"]):
            raise ValueError("Different group counts")
    a,b = summary(endpoint,early),summary(endpoint,late)
    if ref["counts_sha"]!=sufficient(early) or any(not isclose(
            v,float(ref[k]),rel_tol=0.,abs_tol=1.e-14) for k,v in a.items()):
        raise ValueError("Changed endpoint")
    return dict(study=ds,endpoint=endpoint,arm=arm,tool=ARMS[arm],n=len(early),changed=affected,
                lost_positive=a["tp"]-b["tp"],removed_error=a["fp"]-b["fp"],
                **{"reported_"+k:v for k,v in a.items()},**{"root_"+k:v for k,v in b.items()},
                **{"delta_"+k:b[k]-a[k] for k in M},counts_sha=sufficient(late))


def run():
    inventory = keyed(records("R886_inventory"),"dataset","arm")
    units = records("R886_units")
    results = []
    if len(inventory)!=9 or len(units)!=6*sum(n for e,n in N.items() if e!="YGOB"):
        raise ValueError("Readback population")
    for ds in ("ob","three","qfo"):
        for arm in ARMS:
            inv = inventory[ds,arm]
            p,h,n,j = (int(inv[k]) for k in ("official_groups","root_groups","split","affected"))
            if not 0<=n<=h-p or j<2*n or h>int(inv["proteins"]):
                raise ValueError("Impossible nesting")
            for e in (("VGNC","SwissTrees","TreeFam-A") if ds=="qfo" else (STUDIES[ds],)):
                rows = [r for r in units if r["endpoint"]==e and r["arm"]==arm]
                results.append(result(inv,e,rows))
    table(HERE/"R887_effects.tsv",results)


if __name__=="__main__":
    run()
