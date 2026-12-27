"""R883. Fixed QfO endpoint decomposition, not an alternative ranking."""
from itertools import combinations
from math import isclose

import numpy as np

from common import HERE
from endpoint_tables import keyed
from raw_score import sufficient, summary
from report import table
from validation_register import M, records


PRODUCTS = {"seq":1,"groups":2,"native":4}
ARMS = {"control":"OrthoHMM2","recovery":"OrthoHMM2","external":"OrthoFinder"}
REPS = 100000
SEED = 8830027


def paths(values,bit):
    return sum(int(v) for k,v in values.items() if k & bit)


def change(values,a,b):
    common = sum(int(v) for k,v in values.items() if k&a and k&b)
    return common,paths(values,b)-common,paths(values,a)-common


def bootstrap(inputs):
    # Each tree contributes one precision and one recall fraction.
    counts = np.asarray(inputs,dtype=np.float64)
    if len(counts)!=18 or counts.shape!=(18,4):
        raise ValueError("Require all SwissTrees units")
    t,f,n,_ = counts.T
    p,r = (t+2)/(t+f+4),(t+2)/(t+n+4)
    indexes = np.random.default_rng(SEED).integers(len(p),size=(REPS,len(p)))
    pb,rb = np.round(p[indexes].mean(1),8),np.round(r[indexes].mean(1),8)
    return np.column_stack((pb,rb,2*pb*rb/(pb+rb)))


def read_counts(units,links,refs):
    names = {r["unit"]:int(r["positive"]) for r in refs}
    data = keyed(units,"product","unit")
    masks = keyed(links,"mask","unit")
    if not names or len(names)!=len(refs) or len(data)!=3*len(names) or len(masks)!=7*len(names):
        raise ValueError("Unit inventory")
    totals = {col:{k:0 for k in range(1,8)} for col in ("tp","fp")}
    results = {p:[] for p in PRODUCTS}
    for u in sorted(names):
        levels = {}
        for col in totals:
            values = {k:int(masks[str(k),u][col]) for k in range(1,8)}
            if min(values.values())<0 or col=="tp" and sum(values.values())>names[u]:
                raise ValueError("Impossible labelled paths")
            for k,v in values.items():
                totals[col][k] += v
            levels[col] = values
        for product,bit in PRODUCTS.items():
            tp,fp = [paths(v,bit) for v in levels.values()]
            fn = names[u]-tp
            row = data[product,u]
            if [int(row[k]) for k in ("tp","fp","fn")]!=[tp,fp,fn]:
                raise ValueError("Unreconciled product")
            results[product].append((tp,fp,fn,1.))
    return results,totals


def evaluate(row,endpoint):
    arm,tool = row["arm"],row["tool"]
    meta = dict(arm=arm,tool=tool,endpoint=endpoint)
    refs = records("R828_labels",endpoint=endpoint)
    counts,totals = read_counts(records("R882_units",**meta),records("R882_paths",**meta),refs)
    scores,replicas = {},{}
    overall = {k:int(row["mask"+str(k)]) for k in range(1,8)}
    if min(overall.values())<0 or any(max(v[k] for v in totals.values())>overall[k] for k in overall):
        raise ValueError("Global totals")
    for prod,bit in PRODUCTS.items():
        values = counts[prod]
        stats = summary(endpoint,values)
        observation = dict(**meta,product=prod,n=len(values),pairs=paths(overall,bit),**stats,
                           counts_sha=sufficient(values))
        if prod!="groups":
            suffix = "Seq" if prod=="seq" else "Phy"
            ref, = records("R827_scores",study="qfo",configuration=tool+"-"+suffix,arm=arm,endpoint=endpoint)
            if (ref["counts_sha"]!=observation["counts_sha"] or
                    any(str(v)!=ref[k] for k,v in stats.items()) or
                    ref["pairs"]!="NA" and int(ref["pairs"])!=observation["pairs"]):
                raise ValueError("Different official score")
        if arm!="external":
            mode = "seq" if bit==1 else "phy"
            prior, = records("R492_audit",dataset="qfo",arm=arm,mode=mode,endpoint=endpoint)
            n = int(prior["predicted_cross_species_pairs" if bit==4 else "cross_pairs"])
            if (observation["pairs"]!=n or row["seq" if bit==1 else "groups"]!=prior["membership"]
                    or bit==4 and (row["pairs"]!=prior["pairs"] or
                                   overall[4]+overall[5]!=int(prior["pairs_outside_final_groups"]))):
                raise ValueError("Different pair universe")
        scores[prod] = observation
        if endpoint=="SwissTrees":
            replicas[prod] = bootstrap(values)
    contrasts = []
    for before,after in combinations(PRODUCTS,2):
        a,b = PRODUCTS[before],PRODUCTS[after]
        values = dict(**meta,before=before,after=after,draws=REPS if replicas else 0)
        for name,counts_ in (("pairs",overall),*totals.items()):
            kept,gained,lost = change(counts_,a,b)
            if kept+gained!=scores[after][name] or kept+lost!=scores[before][name]:
                raise ValueError("Mismatched absolute counts")
            values.update({name+"_shared":kept,name+"_added":gained,name+"_lost":lost})
        for j,axis in enumerate(M):
            vals = (np.quantile(replicas[after][:,j]-replicas[before][:,j],[.025,.975]) if replicas
                    else (None,None))
            values.update({axis:scores[after][axis]-scores[before][axis],
                           axis+"_low":vals[0],axis+"_high":vals[1]})
        contrasts.append(values)
    for axis in M:
        a,b,c = [r[axis] for r in contrasts]
        if not isclose(a+c,b,rel_tol=0,abs_tol=1e-14):
            raise ValueError("Effects do not add up")
    return list(scores.values()),contrasts


def run():
    inv = keyed(records("R882_inventory"),"arm")
    if (set(inv)!={(a,) for a in ARMS} or len(records("R882_paths"))!=420
            or len(records("R882_units"))!=180):
        raise ValueError("Wrong product inventory")
    stats,contrasts = [],[]
    for key,tool in ARMS.items():
        row = inv[key,]
        if row["tool"]!=tool:
            raise ValueError("Wrong tool")
        for endpoint in ("VGNC","SwissTrees","TreeFam-A"):
            a,b = evaluate(row,endpoint)
            stats.extend(a)
            contrasts.extend(b)
    table(HERE/"R883_scores.tsv",stats)
    table(HERE/"R883_contrasts.tsv",contrasts)


if __name__=="__main__":
    run()
