"""R561. Keep optimistic bounds and cross-pipeline, non-method diagnostics distinct."""
from statistics import mean

from common import HERE,digest,REC
from panel import ENDPOINTS,rows
from report import table
import substrate_limits as limits
from tree_transfer import checked


def metrics(data):
    if len(data)!=len(ENDPOINTS) or set(data)!=set(ENDPOINTS):
        raise ValueError("Missing endpoint")
    vals = [float(data[ep]) for ep in ENDPOINTS]
    if not all(0 <= f <= 1 for f in vals):
        raise ValueError("Invalid F1")
    return dict(zip(ENDPOINTS,vals)) | dict(five=mean(vals),primary=mean(vals[:3]),
                                            balanced=mean([vals[0],mean(vals[1:4]),vals[4]]))


def aggregate(items,layer,axis,targets):
    focus = {r["endpoint"]:r for r in items}
    if len(focus)!=len(items):
        raise ValueError("Duplicate row")
    m = metrics({k:float(r[axis]) for k,r in focus.items()})
    return dict(layer=layer,assumption=axis,**m,reaches_85=m["five"]>=.85,
            insufficient=",".join(k for k in ENDPOINTS if m[k]<targets[k]) or "none")


def counterfactual(items,guide,rule):
    data = [r for r in items if r["guide"]==guide and r["rule"]==rule]
    if len(data)!=5:
        raise ValueError("Incomplete set")
    m = metrics({r["endpoint"]:float(r["f1"]) for r in data})
    return dict(guide=guide,rule=rule,**m,
           precision_losses=",".join(sorted(r["endpoint"] for r in data if float(r["delta_precision"])<0)) or "none",
           recall_losses=",".join(sorted(r["endpoint"] for r in data if float(r["delta_recall"])<0)) or "none")


def expanded(ds,name,entry):
    # The combined table includes the QfO-only negative-class columns.
    projected = dict(dataset=ds,**entry)
    if ds!="qfo" and name=="counterfactual":
        if {"tn","fpr"} & entry.keys():
            raise ValueError("Unexpected negative-class field")
        projected.update(tn="NA",fpr="NA")
    return projected


def read_back():
    # Compare per-dataset outputs to the collected export. Rejected logs
    # are recorded but excluded from this aggregation.
    result = {}
    for name in ("bounds","counterfactual"):
        entries = list(rows(HERE/f"R560b_{name}.tsv"))
        for ds in ("ob","three","qfo"):
            folder,_,_ = checked(ds,"R560b",limits.__file__)
            subset = [r for r in entries if r["dataset"]==ds]
            if (not subset or subset!=[expanded(ds,name,r) for r in rows(folder/f"{name}.tsv")]):
                raise ValueError("Unverified collection")
            if ds=="qfo":
                first = REC/"results/R560-qfo"
                if (subset!=list(rows(HERE/f"R560_{name}.tsv"))
                        or digest(first/f"{name}.tsv")!=digest(folder/f"{name}.tsv")):
                    raise ValueError("QfO differs between runs")
        result[name] = entries
    return result


def run():
    files = read_back()
    targets = {r["endpoint"]:float(r["required_f1"]) for r in rows(HERE/"R547_targets.tsv")
               if r["mode"]=="phy" and r["target"]=="minimum"}
    original = {r["endpoint"]:float(r["f1_recovery"]) for r in rows(HERE/"R493_deltas.tsv") if r["mode"]=="phy"}
    bound = []
    items = files["bounds"]
    for layer in sorted({r["layer"] for r in items}):
        sample = [r for r in items if r["layer"]==layer]
        for r in sample:
            if (float(r["actual"])!=original[r["endpoint"]]
                    or not (float(r["actual"])<=float(r["retain_f"])<=float(r["remove_all_f"]))):
                raise ValueError("Bad opportunity")
        for assumption in ("retain_f","remove_all_f"):
            bound.append(aggregate(sample,layer,assumption,targets))
    swaps = [counterfactual(files["counterfactual"],guide,rule)
             for guide in ("oh","of") for rule in ("reference","guarded")]
    table(HERE/"R561_opportunity.tsv",bound)
    table(HERE/"R561_swaps.tsv",swaps)


if __name__=="__main__":
    run()
