"""R765. Count limits on precision repair, not a deployable rule or threshold."""
from itertools import product
import numpy as np

from broad_report import SEEDS,SIZES,MODES,describe,draws
from common import HERE
from report import table
from validation_register import check,records


def capacity(t,f,truth,after,errors):
    if (min(t,after)<1 or max(t,after)>truth or min(f,errors)<0
            or any(type(x) is not int for x in (t,f,truth,after,errors))):
        raise ValueError("Expected observed integer counts")
    floor = (after*f)//t
    debt = max(0,errors-floor)
    precision = after/(after+errors)
    control = t/(t+f)
    target = ((t*errors+f-1)//f if f else (None if errors else 0))
    required = max(0,target-after) if target is not None else None
    feasible = target is not None and target<=truth
    # If even perfect recall cannot suffice, give the remaining minimum
    # number of false calls requiring removal with all positives present.
    hard = max(0,errors-(truth*f)//t)
    if (bool(debt)!=(t*errors>f*after) or bool(hard)==feasible or hard>debt):
        raise ValueError("Inconsistent integer bound")
    return dict(truth=truth,control_tp=t,control_fp=f,recovery_tp=after,recovery_fp=errors,
                precision_before=control,precision_after=precision,d_precision=precision-control,
                d_recall=(after-t)/truth,d_f1=2*after/(truth+after+errors)-2*t/(truth+t+f),
                fp_limit=floor,remove_fp=debt,required_more_tp=required,remaining_tp=truth-after,
                possible_by_recall=feasible,remove_at_full_recall=hard,
                precision_at_full_recall=truth/(truth+errors))


def budget(x,y):
    truth = int(x["tp"])+int(x["fn"])
    if truth!=int(y["tp"])+int(y["fn"]):
        raise ValueError("Inconsistent truth")
    for r in (x,y):
        t,f = int(r["tp"]),int(r["fp"])
        if (r["status"]!="complete" or t+f!=int(r["predicted_pairs"])
                or t<1 or min(f,int(r["fn"]))<0):
            raise ValueError("Missing attempt or wrong counts")
        for k,v in dict(precision=t/(t+f),recall=t/truth,f1=2*t/(truth+t+f)).items():
            check(r[k],v,k)
    return capacity(int(x["tp"]),int(x["fp"]),truth,int(y["tp"]),int(y["fp"]))


def collect(attempts):
    key = lambda r:(int(r["taxa"]),r["mode"],int(r["seed"]),r["arm"])
    pairs = {key(r):r for r in attempts}
    expected = set(product(SIZES,MODES,SEEDS,("control","recovery")))
    if (len(pairs)!=len(attempts) or set(pairs)!=expected or
            any(r["case"]!=f"dense{n}_{seed}" or r["dataset"]!="p"+str(SEEDS.index(seed))
                for (n,_,seed,_),r in pairs.items())):
        raise ValueError("Expected all nested inputs")
    for n,mode,seed in product(SIZES,MODES,SEEDS):
        row = budget(*(pairs[n,mode,seed,a] for a in ("control","recovery")))
        yield dict(taxa=n,mode=mode,seed=seed,scope="full",**row)


def overview(panel,w):
    for n,mode in product(SIZES,MODES):
        data = [r for r in panel if (r["taxa"],r["mode"])==(n,mode)]
        if [r["seed"] for r in data]!=list(SEEDS):
            raise ValueError("Truncated panel")
        for field in ("d_precision","d_recall","d_f1","remove_fp","remove_at_full_recall"):
            values = np.array([r[field] for r in data])
            yield dict(taxa=n,mode=mode,scope="full",field=field,
                       **describe(w,values),pooled=int(values.sum()) if field.startswith("remove") else None)


def run():
    data = list(collect(records("R704_attempts")))
    table(HERE/"R765_capacity.tsv",data)
    table(HERE/"R765_overview.tsv",list(overview(data,draws())))


if __name__=="__main__":
    run()
