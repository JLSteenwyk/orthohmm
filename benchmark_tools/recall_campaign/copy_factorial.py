"""R801. Full-membership ablation arithmetic and paired SwissTrees contrasts."""
from itertools import product

import numpy as np

from common import HERE
from endpoint_tables import keyed
from matched_frontiers import ratio, score
from report import table
from validation_register import records, check


ENDPOINTS = ("VGNC", "SwissTrees", "TreeFam-A")
CELLS = ("observed", "no_medium", "no_large", "neither")
LAYERS = ("candidate", "events", "root_only", "delivered")
METRICS = ("precision", "recall", "f1")
SEED = 61801


def contrasts(x):
    a = x["observed"]
    for policy in CELLS[1:]:
        if policy in x:
            yield policy, x[policy]-a
    if set(x) == set(CELLS):
        b,c,d = (x[k] for k in CELLS[1:])
        medium = .5*((b-a)+(d-c))
        large = .5*((c-a)+(d-b))
        if not np.allclose(medium+large, d-a, atol=1.e-14, rtol=0):
            raise ValueError("Unbalanced effects")
        yield "medium", medium
        yield "large", large
        yield "interaction", d-b-c+a


def levels(data, policy, endpoint):
    rows = {k:data[policy,endpoint,k] for k in LAYERS}
    for k,record in rows.items():
        values = {field:float(record[field]) for field in METRICS}
        p,r = values["precision"],values["recall"]
        check(values["f1"], 2*p*r/(p+r) if p+r else 0., "F1")
        if min(values.values())<0 or max(values.values())>1:
            raise ValueError("Invalid score")
        ref = data["observed",endpoint,"delivered"]
        for field,v in values.items():
            check(record["delta_"+field], v-float(ref[field]), field)
        for field,best,addition,loss in (("tp","retained_tp","added_tp","lost_tp"),
                                         ("fp","retained_fp","added_fp","removed_fp")):
            if (int(record[field]) != int(record[best])+int(record[addition])
                    or int(ref[field]) != int(record[best])+int(record[loss])):
                raise ValueError("Changed reference counts")
        if int(record["tp"])+int(record["fn"]) != int(ref["tp"])+int(ref["fn"]):
            raise ValueError("Changed truth")
        count = int(record["added_tp"])+int(record["added_fp"])
        if count:
            check(record["marginal_precision"],int(record["added_tp"])/count,"marginal PPV")
        elif record["marginal_precision"]!="NA":
            raise ValueError("Undefined marginal precision")
    return rows


def validate(data, flows, meta, cells):
    if len(data)!=12*len(cells) or len(flows)!=18*len(cells) or len(meta)!=len(cells):
        raise ValueError("Incomplete readbacks")
    for policy in cells:
        info = meta[policy,]
        ref, = records("R795_plans", policy=policy)
        if (info["input_sha"]!=ref["partition"] or info["families"]!=ref["n"]
                or info["trees"]!=ref["trees"] or int(info["outside_delivered_roots"])):
            raise ValueError("Wrong candidate or tree count")
        if policy=="observed":
            old, = records("R756_policy", cell="expanded_phy", dataset="qfo")
            if any(info[k]!=old[k] for k in ("event_hash","root_hash","delivered_hash")):
                raise ValueError("Baseline calls differ")
        for endpoint in ENDPOINTS:
            r = levels(data,policy,endpoint)
            if policy=="observed":
                native, = records("R668_scores",endpoint=endpoint,configuration="OrthoHMM2-Phy",arm="control")
                for k in (*METRICS,"tp","fp","fn"):
                    check(r["delivered"][k],native[k],k)
            for label, key, lost in (("positive","tp","lost_tp"),("negative","fp","removed_fp")):
                buckets = {p:flows[policy,endpoint,label,p] for p in ("joint","lost","new")}
                if int(buckets["lost"]["delivered"]) or int(buckets["new"]["before"]):
                    raise ValueError("Call outside eligible population")
                for b in buckets.values():
                    values = [int(b[k]) for k in ("eligible","events","root_only","delivered")]
                    if (values != sorted(values,reverse=True) or int(b["before"])>values[0]
                            or int(b["before"])!=int(b["retained"])+int(b["removed"])
                            or values[-1]!=int(b["retained"])+int(b["added"])):
                        raise ValueError("Non-nested control output")
                for layer in LAYERS:
                    k = "eligible" if layer=="candidate" else layer
                    current = int(buckets["joint"][k])+int(buckets["new"][k])
                    if current!=int(r[layer][key]):
                        raise ValueError("Layer totals differ")
                final = r["delivered"]
                for short,field in (("retained","retained_"+key),("added","added_"+key),("removed",lost)):
                    if sum(int(v[short]) for v in buckets.values())!=int(final[field]):
                        raise ValueError("Native flow mismatch")


def paired(data, entries, cells, draws):
    ref, = records("R758_proof", dataset="qfo")
    n = int(ref["families"])
    keys = keyed(entries,"policy","layer","unit")
    axes = list(product(cells,LAYERS))
    counts = np.array([[[int(keys[p,k,str(i)][s]) for s in ("tp","fp","fn")] for p,k in axes]
                       for i in range(n)])
    if (len(keys)!=n*len(axes) or np.any(counts<0)
            or (np.ptp(counts[:,:,0]+counts[:,:,2], axis=1)!=0).any()):
        raise ValueError("Changed SwissTrees population")
    point = score("SwissTrees", counts, None, np.ones((1,n)))[0]
    canonical = ratio(np.round(point[:,0],8),np.round(point[:,1],8))
    for (p,k),row,total in zip(axes,canonical,counts.sum(axis=0),strict=True):
        stored = data[p,"SwissTrees",k]
        for field,v in zip((*METRICS,"tp","fp","fn"),(*row,*total),strict=True):
            check(stored[field],v,field)
    weight = np.random.default_rng(SEED).multinomial(n,np.full(n,1/n),size=draws)
    boot = score("SwissTrees", counts, None, weight)
    samples = dict(zip(axes,np.moveaxis(boot,1,0),strict=True))
    for layer in LAYERS:
        for key,x in contrasts({p:samples[p,layer] for p in cells}):
            lo,hi = np.quantile(x,[.025,.975],axis=0)
            for m,a,b in zip(METRICS,lo,hi,strict=True):
                yield (layer,key,m), dict(units=n,draws=draws,seed=SEED,low=a,high=b)


def summarize(data, cells, intervals):
    for ep,layer in product(ENDPOINTS,LAYERS):
        points = {p:np.array([float(data[p,ep,layer][f]) for f in METRICS]) for p in cells}
        for key,values in contrasts(points):
            for field,v in zip(METRICS,values,strict=True):
                bounds = intervals.pop((layer,key,field)) if ep=="SwissTrees" else {}
                yield dict(endpoint=ep,layer=layer,contrast=key,metric=field,delta=v,**bounds)
    if intervals:
        raise ValueError("Extra interval")


def run():
    data = keyed(records("R800_scores"),"policy","endpoint","layer")
    cells = tuple(k for k in CELLS if (k,"VGNC","delivered") in data)
    if "observed" not in cells or len(cells)<2:
        raise ValueError("Missing control or all perturbations")
    flows = keyed(records("R800_flows"),"policy","endpoint","label","region")
    validate(data,flows,keyed(records("R800_audit"),"policy"),cells)
    intervals = dict(paired(data, records("R800_units"), cells, 100000))
    table(HERE/"R801_effects.tsv",list(summarize(data,cells,intervals)))
