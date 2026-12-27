"""R738. Verify and contrast cross-species positives with and without matching."""
from collections import defaultdict
from math import fsum

from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS
from report import table
from validation_register import records,check


KEYS = ("control","recovery","peer","added","lost","oh_only","of_only")
FULL = ("n",)+KEYS
METHODS = KEYS[:3]
EXTRA = {"known","fragment","unflagged","has_hit",
         "isolation_high","isolation_low","excess_high","excess_low"}


def counts(r,prefix="",multiplier=1):
    item = {k:int(r[prefix+k]) for k in FULL}
    n = item["n"]*multiplier
    if multiplier<=0 or n<0 or any(not 0<=item[k]<=n for k in KEYS):
        raise ValueError("Invalid retention counts")
    item["n"] = n
    for k,plus,minus in (("control","added","lost"),("peer","oh_only","of_only")):
        if (item[k]+item[plus]-item[minus]!=item["recovery"] or
                item[k]+item[plus]>n or item[k]<item[minus]):
            raise ValueError("Impossible transition")
    return item


def verify(census):
    base = keyed(records("TRACE_strata"),"endpoint","stratum")
    retained = keyed(records("R162_strata",mode="phy"),"endpoint","stratum")
    if set(k[0] for k in census)!=set(ENDPOINTS):
        raise ValueError("Incomplete panels")
    for (e,label,scope),row in census.items():
        v = counts(row)
        if scope=="cross":
            total = counts(census[e,label,"all"])
            counts({k:total[k]-v[k] for k in FULL})
            if label=="all":
                m = int(base[e,"within_species"]["n"]) if (e,"within_species") in base else 0
                check(total["n"]-v["n"],m,"within species")
            continue
        if scope!="all":
            raise ValueError("Unexpected scope")
        if label not in EXTRA:
            t = base.get((e,label))
            if not t:
                check(v["n"],0,label)
            else:
                check(v["n"],t["n"],label)
                check(v["control"],v["n"]-int(t["misses"]),"trace count")
                check(v["control"]/v["n"],t["final"],"trace recall")
        if (e,label) in retained:
            t = retained[e,label]
            for a,b in zip(FULL[:3]+("added","lost"),
                           ("positives","control_tp","selected_tp","recovered","lost"),strict=True):
                check(v[a],t[b],b)
        if label=="all":
            prior = records("R729_labels",endpoint=e)
            for name in ("oh_only","of_only"):
                check(sum(int(q[name]) for q in prior),v[name],name)
            check(sum(int(q["both"]) for q in prior),v["peer"]-v["of_only"],"intersection")
            for name,arm in zip(METHODS,("control","recovery","external"),strict=True):
                method = "OrthoFinder-Phy" if arm=="external" else "OrthoHMM2-Phy"
                ref, = records("R668_scores",endpoint=e,arm=arm,configuration=method)
                check(v[name],ref["tp"],"true positives")
                check(v["n"]-v[name],ref["fn"],"false negatives")


def pool(rows):
    """Both numerator and denominator refer to the indicated raw subset."""
    n = sum(v["n"] for v in rows)
    return {k:sum(v[k] for v in rows)/n if n else None for k in METHODS}


def average(matched,side):
    """Each row represents 'units' blocks of equal size on each side."""
    n = sum(r["units"] for r in matched)
    return {k:fsum(r[side][k]*r["units"]/r[side]["n"] for r in matched)/n
            if n else None for k in METHODS}


def result(a,b,values):
    diff = {}
    ok = a["recovery"] is not None and b["recovery"] is not None
    for k in METHODS:
        diff["a_"+k] = a[k]
        diff["b_"+k] = b[k]
        diff[k+"_gap"] = a[k]-b[k] if ok else None
    for name,k in (("gain","control"),("vs_peer","peer")):
        for key,arm in (("a_",a),("b_",b)):
            diff[key+name] = arm["recovery"]-arm[k] if arm[k] is not None else None
        diff[name+"_gap"] = diff["a_"+name]-diff["b_"+name] if ok else None
    return dict(**values,**diff)


def contrast(rows,x,y):
    block = []
    for row in rows:
        n = int(row["units"])
        a,b = (counts(row,k+"_",n) for k in ("a","b"))
        if a["n"]+b["n"]==0:
            raise ValueError("Empty stratum on both sides")
        block.append(dict(units=n,a=a,b=b))
    for side,raw in zip(("a","b"),(x,y),strict=True):
        for k in FULL:
            check(sum(r[side][k] for r in block),raw[k],"balanced "+k)
    matched = [r for r in block if r["a"]["n"] and r["b"]["n"]]
    values = dict(matched=sum(r["units"] for r in matched),
                  a_only=sum(r["units"] for r in block if not r["b"]["n"]),
                  b_only=sum(r["units"] for r in block if not r["a"]["n"]),
                  a_n=sum(r["a"]["n"] for r in matched),b_n=sum(r["b"]["n"] for r in matched))
    return result(average(matched,"a"),average(matched,"b"),values)


def run():
    census = keyed(records("R737_census"),"endpoint","stratum","scope")
    verify(census)
    matched = defaultdict(list)
    all_rows = records("R737_matched")
    keyed(all_rows,"endpoint","stratum","reference","unit","a_n","b_n")
    for r in all_rows:
        matched[r["endpoint"],r["stratum"],r["reference"],r["unit"]].append(r)
    contrasts = []
    design = records("R737_design")
    keyed(design,"endpoint","stratum")
    expected = set()
    for row in design:
        e,k,l = (row[name] for name in ("endpoint","stratum","reference"))
        expected.update((e,tag,scope) for tag in ("all",k,l) for scope in ("all","cross"))
        a,b = (counts(census[e,label,"cross"]) for label in (k,l))
        cross = counts(census[e,"all","cross"])
        counts({name:cross[name]-a[name]-b[name] for name in FULL})
        numerator = {side+"_"+name:r[name] for side,r in (("a",a),("b",b))
                     for name in ("added","lost","oh_only","of_only")}
        info = dict(endpoint=e,stratum=k,reference=l,**numerator)
        values = dict(matched=None,a_only=None,b_only=None,a_n=a["n"],b_n=b["n"])
        contrasts.append(dict(**info,unit="raw",**result(pool([a]),pool([b]),values)))
        for unit in ("species","label"):
            if unit=="label" and e=="TreeFam-A":
                continue
            rows = matched.pop((e,k,l,unit),[])
            rec = contrast(rows,a,b)
            contrasts.append(dict(endpoint=e,stratum=k,reference=l,unit=unit,**rec))
    if matched or expected!=set(census) or len(design)!=66:
        raise ValueError(("Unexpected groups",len(design),len(matched)))
    table(HERE/"R738_contrasts.tsv",contrasts)


if __name__=="__main__":
    run()
