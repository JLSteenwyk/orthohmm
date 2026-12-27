"""R679. Recompute optimistic fixed-family opportunities with just the unit counts."""
from fractions import Fraction as F
from statistics import mean

from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS,prf,rows
from precision_headroom import POOLED,TARGETS,first
from report import table


LAYERS = ("none","membership","candidate","closure","pre_closure",
          "calibrated_closure","all_internal","all_eligible")
N_UNITS = dict(zip(ENDPOINTS,(70,1,18,1,1)))


def agree(x,y):
    if not abs(float(x)-float(y))<=1e-13:
        raise ValueError(("Wrong count or score",x,y))


def unit(r):
    z = {k:int(r[k]) for k in ("tp","fp","fn","divisor",*LAYERS)}
    if (min(z.values())<0 or not z["divisor"] or z["none"] or not
            max(z["candidate"],z["membership"])<=z["closure"]<=min(z["calibrated_closure"],z["pre_closure"])
            or not max(z["calibrated_closure"],z["pre_closure"])<=z["all_internal"]<=z["all_eligible"]<=z["fn"]):
        raise ValueError("Invalid opportunity")
    if r["endpoint"]!="OrthoBench" and z["divisor"]!=1:
        raise ValueError("Unexpected family weighting")
    return z


def oracle(ep,data,layer,remove=False,outside=0):
    if outside and (ep not in POOLED or len(data)!=1):
        raise ValueError("No pooled outside adjustment here")
    correct = total = reported = F(0)
    macro = ep in ("SwissTrees","TreeFam-A")
    for r in data:
        tp = r["tp"]+r[layer]+outside
        pos = r["tp"]+r["fn"]
        called = tp+(0 if remove else r["fp"])
        if not 0<=outside<=r["all_eligible"]-r[layer] or not tp<=pos:
            raise ValueError("Ineligible reference")
        if macro:
            correct+=F(tp+2,called+4)
            total+=F(tp+2,pos+4)
        else:
            correct+=F(tp,r["divisor"])
            reported+=F(called,r["divisor"])
            total+=F(pos,r["divisor"])
    if macro:
        return prf(round(float(correct/len(data)),8),round(float(total/len(data)),8))
    return prf(float(correct/reported) if reported else 0.,float(correct/total))


def compile_units(ep,items,expected,independent,observed):
    if len(items)!=N_UNITS[ep] or {int(r["index"]) for r in items}!=set(range(len(items))):
        raise ValueError("Incomplete units")
    data = [unit(r) for r in items]
    for key in ("tp","fp","fn"):
        value = sum(r[key] for r in data)
        agree(value,observed[key])
        if key!="fn":
            agree(value,independent[key])
    for key in ("candidate","closure"):
        agree(sum(r[key] for r in data),independent["direct" if key=="candidate" else "closure"])
    actual = oracle(ep,data,"none")
    for k,v in zip(("precision","recall","f1"),actual):
        agree(v,observed[k])
    agree(actual[2],independent["observed"])
    for layer in LAYERS:
        n = sum(r[layer] for r in data)
        outside = sum(r["all_eligible"]-r[layer] for r in data)
        z = expected[layer,ep]
        agree(n,z["available"])
        for remove,prefix in ((False,"retain"),(True,"remove_all")):
            p,r,f = oracle(ep,data,layer,remove)
            for k,v in ((prefix+"_p",p),("recall",r),(prefix+"_f",f)):
                agree(z[k],v)
            if layer=="closure":
                agree(f,independent["remove_all_fp" if remove else "keep_prior_fp"])
            need = None
            if ep in POOLED:
                meets = lambda i:oracle(ep,data,layer,remove,i)[2]>=TARGETS[ep]
                need = first(outside,meets)
                if need is not None and (not meets(need) or need>0 and meets(need-1)):
                    raise ValueError("Not minimal")
                if layer=="closure":
                    agree(need,independent["outside_needed_"+("perfect" if remove else "retain")])
            yield dict(endpoint=ep,layer=layer,assumption=prefix+"_f",tp_added=n,
                       outside_eligible=outside,minimum_outside_to_target=need,precision=p,recall=r,f1=f)


def result():
    units = list(rows(HERE/"R678_units.tsv"))
    empirical = keyed(rows(HERE/"R492_audit.tsv"),"arm","mode","endpoint")
    expected = keyed(rows(HERE/"R560b_bounds.tsv"),"layer","endpoint")
    second = keyed(rows(HERE/"R562_check.tsv"),"endpoint")
    targets = keyed(rows(HERE/"R561_opportunity.tsv"),"layer","assumption")
    if len(units)!=sum(N_UNITS.values()):
        raise ValueError("Wrong count of units")
    out = [r for ep in ENDPOINTS for r in compile_units(ep,[x for x in units if x["endpoint"]==ep],
           expected,second[ep,],empirical["recovery","phy",ep])]
    for name in LAYERS:
        for axis in ("retain_f","remove_all_f"):
            f = [r["f1"] for r in out if (r["layer"],r["assumption"])==(name,axis)]
            a = targets[name,axis]
            for k,v in zip(ENDPOINTS,f,strict=True):
                agree(a[k],v)
            agree(a["five"],mean(f))
            agree(a["primary"],mean(f[:3]))
            agree(a["balanced"],mean([f[0],mean(f[1:4]),f[4]]))
    return out


def run():
    table(HERE/"R679_envelope.tsv",result())


if __name__=="__main__":
    run()
