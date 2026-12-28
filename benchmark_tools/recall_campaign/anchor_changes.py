"""R1040. Exact additive changes for weighted pair and gene metrics."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records


METHODS = ("OrthoHMM2-Seq","OrthoHMM2-Phy")
ARMS = ("control","recovery")
DIRECTIONS = ("lower","same","higher")
METRICS = ("pair_precision","pair_recall","precision","recall")
EFFECTS = ("via_true","via_false",*METRICS)
FIELDS = ("anchors","purity_gained","purity_lost","old_singletons","new_singletons")


def direction(x,y):
    return "lower" if y<x else "higher" if y>x else "same"


def parse(records_,sizes):
    seen = Counter()
    totals = Counter()
    rows = []
    for r in records_:
        unit,n,w = (int(r[k]) for k in ("unit","n","count"))
        if w<1 or n<2 or sizes.get(unit)!=n:
            raise ValueError("Family count")
        values = [tuple(int(r[t+"_"+k]) for k in ("hit","out","size")) for t in ("old","new")]
        if any(not 1<=a<=n or e<0 or a+e>s for a,e,s in values):
            raise ValueError("Anchor size")
        key = (unit,*values)
        seen[key] += 1
        totals[unit] += w
        rows.append((unit,n,w,*values))
    if not seen or max(seen.values())!=1 or dict(totals)!=sizes:
        raise ValueError("Unpaired reference counts")
    return rows


def validate(method,rows):
    for j,arm in enumerate(ARMS):
        args = dict(configuration=method,arm=arm)
        raw, = records("R827_scores",study="ob",**args)
        proof, = records("R1039_inputs",**args)
        cells = records("R1033_cells",source="local",**args)
        if (int(proof["genes"])!=sum(w for _,n,w,x,y in rows) or
                int(proof["cells"])!=len(cells) or proof["proteins"]!=raw["assigned"] or
                any(proof[k]!=raw[k] for k in ("groups","inputs","references","prediction"))):
            raise ValueError("Input binding")
        prior,recovered = Counter(),Counter()
        for r in cells:
            a,s,u = map(int,(r["hit"],r["size"],r["masked"]))
            prior[int(r["unit"]),a,s-u-a,s] += a
        for i,n,w,x,y in rows:
            recovered[(i,*(y if j else x))] += w
        if recovered!=prior:
            raise ValueError("Different assignment margins")


def rates(rows,index,omit):
    assigned = Counter()
    for row in rows:
        if not omit or row[index][2]>1:
            assigned[row[0]] += row[2]
    result = []
    for row in rows:
        i,n,w = row[:3]
        a,e,s = row[index]
        h = F((a-1)*w,2*(n-1))
        f = F(e*w,n-1)
        weight = F(n*w,assigned[i]) if not omit or s>1 else F(0)
        result.append((h,f,weight*F(a,a+e),weight*F(a,n)))
    return result


def total(items,N):
    h,f,p,r = map(sum,zip(*items))
    return dict(pair_precision=h/(h+f) if h+f else F(0),pair_recall=2*h/N,
                precision=p/N,recall=r/N),h+f


def account(rows,omit):
    N = sum(w for i,n,w,x,y in rows)
    old,new = (rates(rows,i,omit) for i in (3,4))
    base,den0 = total(old,N)
    after,den = total(new,N)
    if not den or not den0:
        raise ValueError("No paired precision denominator")
    strata = {k:{**dict.fromkeys(FIELDS,0),**dict.fromkeys(EFFECTS,F(0))}
              for k in product(DIRECTIONS,repeat=2)}
    p0 = base["pair_precision"]
    for (i,n,w,x,y),left,right in zip(rows,old,new,strict=True):
        a,e,s = x
        b,f,t = y
        r = strata[direction(a,b),direction(e,f)]
        r["anchors"] += w
        r["purity_gained"] += w*(a*f<b*e)
        r["purity_lost"] += w*(a*f>b*e)
        r["old_singletons"] += w*(s==1)
        r["new_singletons"] += w*(t==1)
        dh,df,dp,dr = (v-u for u,v in zip(left,right))
        r["via_true"] += (1-p0)*dh/den
        r["via_false"] -= p0*df/den
        r["pair_precision"] = r["via_true"]+r["via_false"]
        r["pair_recall"] += 2*dh/N
        r["precision"] += dp/N
        r["recall"] += dr/N
    summary = {k:sum(r[k] for r in strata.values()) for k in FIELDS+EFFECTS}
    if summary["anchors"]!=N or any(after[k]-base[k]!=summary[k] for k in METRICS):
        raise ValueError("Incomplete precision decomposition")
    return base,after,summary,strata


def output(data):
    return {k:float(v) if k in EFFECTS else v for k,v in data.items()}


def run():
    refs = records("R1033_families")
    sizes = {int(r["unit"]):int(r["n"]) for r in refs}
    if (len(refs)!=len(sizes) or len(refs)!=70 or sum(sizes.values())!=1895 or
            len(records("R1039_inputs"))!=4 or
            {r["configuration"] for r in records("R1039_anchors")}!=set(METHODS)):
        raise ValueError("Panel coverage")
    original = keyed(records("R1034_scores"),"configuration","arm","singletons")
    total_rows,details = [],[]
    for method in METHODS:
        rows = parse(records("R1039_anchors",configuration=method),sizes)
        validate(method,rows)
        for mode in ("retain","omit"):
            key = dict(configuration=method,singletons=mode)
            before,after,summary,cells = account(rows,mode=="omit")
            for arm,rates_ in zip(ARMS,(before,after)):
                for metric,value in rates_.items():
                    check(value,original[method,arm,mode][metric],metric)
            total_rows.append(dict(**key,**output(summary)))
            for (hits,out),r in cells.items():
                details.append(dict(**key,hit_direction=hits,out_direction=out,**output(r)))
    table(HERE/"R1040_changes.tsv",total_rows)
    table(HERE/"R1040_components.tsv",details)
