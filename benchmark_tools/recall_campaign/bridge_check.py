"""R924. Verify changes via count arithmetic and price any loss of precision."""
from fractions import Fraction
from heapq import heappush, heappop
from statistics import mean

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import M, check, records


def rates(ep,data):
    if ep=="VGNC":
        (t,f,m), = data
        p, r = t/(t+f), t/(t+m)
    else:
        p = round(float(mean(Fraction(t+2,t+f+4) for t,f,m in data)),8)
        r = round(float(mean(Fraction(t+2,t+m+4) for t,f,m in data)),8)
    return p,r,2*p*r/(p+r)


def cost(ep, current, target):
    """Additional TP, keeping all FP. Allow optimistic access to every missed label."""
    if rates(ep,current)[0] >= target:
        return 0
    if ep=="VGNC":
        (t,f,m), = current
        if (t+m)/(t+f+m)<target:
            return None
        lo, hi = 0, m
        while hi>lo+1:
            k = (hi+lo)//2
            if (t+k)/(t+f+k) < target:
                lo = k
            else:
                hi = k
        return hi
    # With the new errors fixed, the gain from one more positive is
    # (f+2)/((t+f+4)(t+f+5)), nonincreasing within every scoring unit.
    data = list(current)
    def next_step(i):
        t,f,m = data[i]
        if m>0:
            q = t+f+4
            heappush(steps,(-Fraction(f+2,q*(q+1)),i))
    steps = []
    for i in range(len(data)):
        next_step(i)
    n = 0
    while steps:
        _, i = heappop(steps)
        t,f,m = data[i]
        data[i] = (t+1,f,m-1)
        n += 1
        if rates(ep,data)[0] >= target:
            return n
        next_step(i)
    return None


def confirm(ep,original,after,record):
    if (len(original)!=(18 if ep=="SwissTrees" else 1) or len(original)!=len(after)
            or any(t<0 or g<0 or x<t or f<g or z<0 or x+z!=t+m
                   for (t,g,m),(x,f,z) in zip(original,after,strict=True))):
        raise ValueError("Invalid retained counts")
    reference = rates(ep,original)
    result = rates(ep,after)
    for k,x,y in zip(M,reference,result,strict=True):
        if float(record[k])!=y or float(record["delta_"+k])!=y-x:
            raise ValueError("Incorrect effect")
    needed = cost(ep,after,reference[0])
    maximum = rates(ep,[(t+m,f,0) for t,f,m in after])[0]
    if ((needed is None)!=(maximum<reference[0])
            or (needed==0)!=(result[0]>=reference[0])):
        raise ValueError("Unexplained precision reversal")
    return dict(loss=int(result[0]<reference[0]), extra_tp=needed,
                can_recover=int(needed is not None), remaining=sum(z for _,_,z in after),
                ceiling_p=maximum, delta_f1=result[2]-reference[2])


def verify():
    keys = ("VGNC","SwissTrees","TreeFam-A")
    grid = keyed(records("R923_effects"),"rule","kind","endpoint")
    counts = keyed(records("R922_units"),"rule","endpoint","unit")
    summaries = keyed(records("R923_panel"),"rule","kind")
    output = []
    rules = ("protein","block","incident","any_hit","speciation","uncertain")
    for label in rules:
        result = {}
        for ep in keys:
            base, obs = [], []
            for j in range(18 if ep=="SwissTrees" else 1):
                row = counts.pop((label,ep,str(j)))
                for prefix,group in (("old_",base),("",obs)):
                    group.append(tuple(int(row[prefix+k]) for k in ("tp","fp","fn")))
            bound = [(t,old[1],m) for old,(t,_,m) in zip(base,obs,strict=True)]
            for kind,data in (("observed",obs),("perfect_additions",bound)):
                flag = confirm(ep,base,data,grid.pop((label,kind,ep)))
                result[ep,kind] = flag
                output.append(dict(rule=label,kind=kind,endpoint=ep,**flag))
        gains = {}
        for kind in ("observed","perfect_additions"):
            row = summaries.pop((label,kind))
            gains[kind] = sum(result[e,kind]["delta_f1"] for e in keys)/5
            check(row["delta_mean"],gains[kind],"five-way increment")
            loss = any(result[e,kind]["loss"] or result[e,kind]["delta_f1"]<0 for e in keys)
            if bool(int(row["no_loss"]))==loss or bool(int(row["effect"]))!=(gains[kind]>=.002):
                raise ValueError("Changed threshold decision")
        if gains["observed"]>gains["perfect_additions"]:
            raise ValueError("Impossible gain")
    if grid or counts or summaries:
        raise ValueError("Extra controls or endpoints")
    return output


def run():
    table(HERE/"R924_checks.tsv",verify())
