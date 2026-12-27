"""R932. Family-resampled incremental effects of the fixed quartet rules."""
from types import SimpleNamespace

import numpy as np

from bridge_panel import anchor
from common import HERE
from endpoint_tables import keyed, values
from exchange_summary import interval, N
from matched_frontiers import score
from panel import aggregate, ENDPOINTS
from report import table
from scores import flatten
from split_limit import PHY, RATES
from validation_register import check, records


ORDER = ("plain","clean","two","clique","path","unvetoed")
DRAW = {"OrthoBench":61929,"SwissTrees":61930,"Three Kingdoms":61931}
SIZES = dict(zip(ENDPOINTS,(70,1,18,1,255),strict=True))


def summary(base,arms):
    inputs = anchor("R138")
    previous = anchor("R002")
    original = aggregate({**inputs,**previous})[PHY]
    frozen = aggregate(inputs)[PHY]
    if base!=inputs[PHY] or set(arms)!=set(ORDER):
        raise ValueError("Incomplete intervention")
    controls = {"R138":base,"R002":previous[PHY],"historical":anchor("historical")[PHY]}
    for name in ORDER:
        arm = arms[name]
        result = aggregate({**inputs,PHY:arm})[PHY]
        flags = {}
        for source,control in controls.items():
            flags[source+"_min_p"] = min(arm[e][0]-control[e][0] for e in ENDPOINTS)
            flags[source+"_min_f"] = min(arm[e][2]-control[e][2] for e in ENDPOINTS)
        gains = [arm[e][1]-previous[PHY][e][1]>=.02 for e in ENDPOINTS]
        recall = sum(gains)>=2 and any(gains[:3])
        stable = min(flags.values())>=0 and arm["Three Kingdoms"][0]==1
        delta = result["mean_F1"]-frozen["mean_F1"]
        meets = stable and recall and result["mean_rank"]<original["mean_rank"] and delta>=.002
        yield dict(rule=name,**result,**flags,delta_mean=delta,delta_rank=result["mean_rank"]-frozen["mean_rank"],
                   no_loss=int(stable),recall_goal=int(recall),effect=int(delta>=.002),point_pass=int(meets),
                   primary=int(name=="path"),eligible=int(name=="path" and meets))


def review(endpoint,units,parts,counts,proof,original):
    n = SIZES[endpoint]
    w = np.array([float(r["weight"]) for r in units])
    old,new = (np.array([[float(r[k+field]) for field in ("tp","fp","fn")] for r in units])
               for k in ("old_",""))
    effects = np.array([[[float(r[h+"_"+k]) for k in ("tp","fp")] for h in ("direct","induced")]
                        for r in parts])
    mass = effects.sum(axis=1)
    if (len(w)!=n or np.any(w<=0) or min(effects.min(),old.min(),new.min())<0 or
            np.any((effects*2)%1!=0) or not np.array_equal(new-old,np.column_stack([mass,-mass[:,0]]))
            or np.any((effects%1!=0) if endpoint!="Three Kingdoms" else (effects[:,:,0]%1!=0))):
        raise ValueError("Unbalanced unit contributions")
    ref = SimpleNamespace(name=endpoint,macro=endpoint in ("SwissTrees","TreeFam-A"))
    if endpoint=="OrthoBench":
        ref.groups = {i:range(1+round(1/x)) for i,x in enumerate(w)}
        if any(1/(len(ref.groups[i])-1)!=x for i,x in enumerate(w)):
            raise ValueError("OrthoBench weights")
    elif np.any(w!=1):
        raise ValueError("Unexpected endpoint weight")
    actual = flatten(ref,new)
    if (flatten(ref,old)!=original or actual!=values(counts) or actual!=values(proof)
            or int(counts["lost_tp"]) or int(counts["removed_fp"])
            or not np.array_equal(new.sum(axis=0),[int(counts[k]) for k in ("tp","fp","fn")])
            or int(proof["verified_units"])!=n):
        raise ValueError("Endpoint or verification differs")
    for key,delta in zip(RATES,np.subtract(actual,original),strict=True):
        check(delta,counts["delta_"+key],key)
    for k in ("direct","induced"):
        if int(counts[k+"_scored"])!=int(proof[k+"_labelled"]):
            raise ValueError("Changed score coverage")
    parts = {}
    for i,prefix in enumerate(("direct","induced","added")):
        x = effects[:,i] if i<2 else mass
        weighted = w@x
        for j,k in enumerate(("tp","fp")):
            if int(counts[prefix+"_"+k])!=x[:,j].sum():
                raise ValueError("Wrong number of scoring incidences")
            if i<2:
                check(weighted[j],proof[prefix+"_w_"+k],prefix)
        parts[prefix+"_precision"] = float(weighted[0]/weighted.sum()) if weighted.sum() else None
    if parts["added_precision"] is not None:
        check(counts["marginal_precision"],parts["added_precision"],"marginal precision")
    elif counts["marginal_precision"]!="NA":
        raise ValueError("Precision of zero additions")
    return actual,parts,w,old,new


def paired(endpoint,w,old,arms):
    if endpoint not in DRAW:
        raise ValueError("No paired units")
    seed = DRAW[endpoint]
    rng = np.random.default_rng(seed)
    n = len(w)
    comparisons = np.stack([old,*arms],axis=1)
    for start in range(0,N,500):
        sample = rng.multinomial(n,np.full(n,1/n),size=min(500,N-start))
        grid = score(endpoint,comparisons,w,sample)
        yield grid[:,1:]-grid[:,:1]


def effects():
    base = anchor("R138")[PHY]
    data = keyed(records("R930_scores"),"rule","endpoint")
    proof = keyed(records("R931_checks"),"rule","endpoint")
    units = keyed(records("R930_units"),"rule","endpoint","index")
    parts = keyed(records("R931_parts"),"rule","endpoint","index")
    audit = keyed(records("R930_audit"),"rule","dataset")
    if (data.keys()!=proof.keys() or len(data)!=30 or units.keys()!=parts.keys() or
            len(units)!=6*sum(SIZES.values()) or len(audit)!=18):
        raise ValueError("Incomplete verification")
    point,windows,arms = [],[],{k:{} for k in ORDER}
    for ep in ENDPOINTS:
        stored,axes = None,[]
        for name in ORDER:
            row = data[name,ep]
            by = audit[name,row["dataset"]]
            result = proof[name,ep]
            if (any(by[k]!=result[k] for k in ("matches","direct","added","eligible","proposals"))
                    or int(by["added"])!=int(row["added_unscored"])+int(row["added_scored"])
                    or int(by["added"])!=int(by["direct"])+int(by["induced"])
                    or int(by["direct"])<int(row["direct_scored"]) or int(by["induced"])<int(row["induced_scored"])):
                raise ValueError("Unbalanced exposure counts")
            left,right = ([z[name,ep,str(i)] for i in range(SIZES[ep])] for z in (units,parts))
            scores,margins,w,old,new = review(ep,left,right,row,result,base[ep])
            if stored is None:
                stored = w,old
            elif not np.array_equal(stored[0],w) or not np.array_equal(stored[1],old):
                raise ValueError("Alternatives have different controls")
            arms[name][ep]=scores
            axes.append(new)
            delta = np.subtract(scores,base[ep])
            point.append(dict(rule=name,endpoint=ep,**dict(zip(RATES,scores)),**margins,
                            **{"delta_"+k:d for k,d in zip(RATES,delta)},
                            scored_fraction=int(row["added_scored"])/int(by["added"]) if int(by["added"]) else None,
                            precision_loss=int(delta[0]<0),f1_loss=int(delta[2]<0)))
        if ep in DRAW:
            samples = np.concatenate(list(paired(ep,*stored,axes)))
            for i,name in enumerate(ORDER):
                delta = np.subtract(arms[name][ep],base[ep])
                windows.extend(interval(samples[:,i],delta,SIZES[ep],DRAW[ep],rule=name,endpoint=ep))
    return list(summary(base,arms)),point,windows


def run():
    panel,detail,draws = effects()
    for name,rows in (("panel",panel),("effects",detail),("paired",draws)):
        table(HERE/("R932_"+name+".tsv"),rows)


if __name__=="__main__":
    run()
