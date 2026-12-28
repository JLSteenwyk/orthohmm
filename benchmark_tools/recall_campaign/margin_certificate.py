"""R975. Check both sides of the reported margins from exact contributions."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS
from report import table
from validation_register import check, movement, records, verify_counts


def number(v):
    q = F(str(v))
    if q<0 or q.denominator!=1:
        raise ValueError("Invalid count")
    return int(q)


def units(mode,ep):
    query = dict(endpoint=ep,configuration="OrthoHMM2-"+mode.title())
    first,last = (records(name,**query) for name in ("R694b_units","R668_units"))
    moves = records("R720a_moves",endpoint=ep,mode=mode)
    n = {"OrthoBench":70,"Three Kingdoms":255,"SwissTrees":18}.get(ep,0)
    a, = records("R492_audit",arm="control",mode=mode,endpoint=ep)
    b, = records("R492_audit",arm="recovery",mode=mode,endpoint=ep)
    if {len(first),len(last),len(moves)}!={n}:
        raise ValueError("Unexpected units")
    if not n:
        first,last,moves = [a],[b],[b]
    for lines,ref in ((first,a),(last,b)):
        for k in ("tp","fp","fn"):
            if sum(number(r[k]) for r in lines)!=number(ref[k]):
                raise ValueError("Different totals")
    caps,weights = [],[]
    for i,(u,v,m) in enumerate(zip(first,last,moves,strict=True)):
        if n and {r["index"] for r in (u,v,m)}!={str(i)}:
            raise ValueError("Unit mismatch")
        c = movement(m)
        verify_counts(c,u,v)
        caps.append(c["added_tp"])
        w = F(1)
        if ep=="OrthoBench":
            pairs = number(u["tp"])+number(u["fn"])
            divisor = (isqrt(8*pairs+1)-1)//2
            if divisor*(divisor+1)!=2*pairs:
                raise ValueError("Expected a complete reference")
            w = F(1,divisor)
        if n:
            for row in (u,v,m):
                check(row["weight"],w,"weight")
        weights.append(w)
    if sum(caps)!=movement(b)["added_tp"]:
        raise ValueError("Capacity mismatch")
    return first,last,weights,caps


def fractions(rows,weights,tree):
    # The coefficient of each TP is also the cost of replacing it.
    t = [number(r["tp"]) for r in rows]
    coeff = []
    for key in ("fp","fn"):
        d = [a+number(r[key]) for a,r in zip(t,rows,strict=True)]
        if tree:
            coeff.append([F(1,len(t)*(z+4)) for z in d])
        else:
            total = sum(w*z for w,z in zip(weights,d,strict=True))
            coeff.append([w/total for w in weights])
    base = [sum(w*(a+2*tree) for w,a in zip(c,t,strict=True)) for c in coeff]
    return base,coeff


def extreme(cost,capacity,k,sign):
    """Produce a placement and bound every placement via a unit price."""
    if not 0<=k<=sum(capacity):
        raise ValueError("Capacity exceeded")
    values = [sign*x for x in cost]
    slots = [i for i,n in enumerate(capacity) for _ in range(n)]
    slots.sort(key=lambda i:-values[i])
    used = [0]*len(values)
    for i in slots[:k]:
        used[i]+=1
    limit = values[slots[max(0,k-1)]]
    # No k replacements can exceed k times this price plus the
    # entire excess available in units above the price.
    bound = limit*k + sum(n*max(0,v-limit) for v,n in zip(values,capacity,strict=True))
    if bound!=sum(n*v for n,v in zip(used,values,strict=True)):
        raise ValueError("Inequality is not tight")
    return used


def assess(rows,caps,initial,control,coeff,tree):
    def rounded(x):
        return round(x,8) if tree else x

    for row in rows:
        a = ("precision","recall").index(row["axis"])
        sign = {"most":1,"least":-1}[row["order"]]
        safe = number(row["last_safe_n"])
        count = number(row["added_tp"])
        if count!=sum(caps):
            raise ValueError("Incorrect replacement total")
        def rates(k):
            used = extreme(coeff[a],caps,k,sign)
            p,r = [rounded(x-sum(z*c for z,c in zip(used,w,strict=True)))
                   for x,w in zip(initial,coeff,strict=True)]
            return (p,r)[a],2*p*r/(p+r) if p+r else 0
        target = rounded(control[a])
        check(row["control"],target,"control")
        check(row["recovery"],rounded(initial[a]),"recovery")
        check(row["one"],rates(1)[0],"one")
        x,y = rates(safe)
        check(row["last_rate"],x,"before")
        check(row["last_f1"],y,"F1 before")
        if x<target:
            raise ValueError("Already below control")
        after = None
        if safe==count:
            if {row[k] for k in ("first_loss_n","first_rate","first_f1")}!={"NA"}:
                raise ValueError("Spurious crossing")
        else:
            after,y = rates(safe+1)
            if after>=target or number(row["first_loss_n"])!=safe+1:
                raise ValueError("Crossing not strict or count incorrect")
            check(row["first_rate"],after,"after")
            check(row["first_f1"],y,"F1 after")
        yield dict(mode=row["mode"],endpoint=row["endpoint"],axis=row["axis"],order=row["order"],
                   added_tp=count,last_safe_n=safe,before_margin=float(x-target),
                   first_loss_n=row["first_loss_n"],
                   after_margin="NA" if after is None else float(after-target),
                   tight=True)


def certify(data):
    keys = keyed(data,"mode","endpoint","axis","order")
    output = []
    for mode,ep in product(("seq","phy"),ENDPOINTS):
        before,after,w,caps = units(mode,ep)
        macro = ep in ("SwissTrees","TreeFam-A")
        control,_ = fractions(before,w,macro)
        recovered,coeff = fractions(after,w,macro)
        rows = [keys.pop((mode,ep,k,order)) for k,order in
                product(("precision","recall"),("most","least"))]
        output.extend(assess(rows,caps,recovered,control,coeff,macro))
    if keys:
        raise ValueError("Extra comparisons")
    return output


def run():
    table(HERE/"R975_checks.tsv",certify(records("R974_margins")))


if __name__=="__main__":
    run()
