"""R825. Partition delivered changes by family input and supplied species tree."""
from itertools import product

import numpy as np

from common import HERE
from copy_factorial import ENDPOINTS, METRICS
from copy_joint import verify_transition
from endpoint_tables import keyed, values
from matched_frontiers import ratio, score
from report import table
from validation_register import records, check


SEED = 61818
STRATA = {"active":("observed","no_large"), "inactive":("no_medium","neither")}
CELLS = ("AA","BA","AB","BB")  # family source, guide source
MOVES = {"family_A":("AA","BA"),"family_B":("AB","BB"),
         "guide_A":("AA","AB"),"guide_B":("BA","BB"),"total":("AA","BB")}


def terms(x):
    result = {name:x[b]-x[a] for name,(a,b) in MOVES.items()}
    for k in ("family","guide"):
        result[k] = (result[k+"_A"]+result[k+"_B"])/2
    result["interaction"] = result["family_B"]-result["family_A"]
    if (not np.allclose(result["interaction"],result["guide_B"]-result["guide_A"],atol=1e-14,rtol=0)
            or not np.allclose(result["family"]+result["guide"],result["total"],atol=1e-14,rtol=0)):
        raise ValueError("Nonadditive decomposition")
    return result


def verify_cells(x,moves,audit,homes,source):
    if (len(x),len(moves),len(audit))!=(24,30,8):
        raise ValueError("Incomplete paired guide study")
    for medium,end in product(STRATA,ENDPOINTS):
        a,b = STRATA[medium]
        for key in CELLS:
            h,g = [a if c=="A" else b for c in key]
            obs = x[medium,key,end]
            meta = audit[medium,key]
            if (meta["policy"]!=h or meta["guide_source"]!=g or meta["guide"]!=homes[g,]["guide"]
                    or meta["input_sha"]!=homes[h,]["input_sha"] or meta["trees"]!=homes[h,]["trees"]):
                raise ValueError("Changed anchor or guide")
            counts = [int(obs[k]) for k in ("positive_keys","negative_keys","unlabelled")]
            if (min(counts)<0 or sum(counts)!=int(meta["pairs"])
                    or counts[0]>int(obs["tp"]) or counts[1]>int(obs["fp"])):
                raise ValueError("Invalid call coverage")
            if key[0]==key[1]:
                if (meta["pairs_sha"]!=homes[h,]["pairs_sha"] or meta["receipt"]!=homes[h,]["sha"]
                        or meta["pairs"]!=homes[h,]["delivered_pairs"]):
                    raise ValueError("Different native output")
                for k in (*METRICS,"tp","fp","fn"):
                    check(obs[k],source[h,end][k],k)
            elif homes[h,]["guide"]==homes[g,]["guide"]:
                if meta["pairs_sha"]!=homes[h,]["pairs_sha"] or meta["identity"]!="True":
                    raise ValueError("Identical donor did not preserve calls")
            elif meta["identity"]!="False":
                raise ValueError("A donor swap was omitted")
        for term,(left,right) in MOVES.items():
            row = moves[medium,end,term]
            ref = moves[medium,"VGNC",term]
            if any(row[k]!=ref[k] for k in ("common","removed","new")):
                raise ValueError("Endpoint-dependent native inventory")
            start,stop = (x[medium,k,end] for k in (left,right))
            verify_transition(row,start,stop)
            if int(start["tp"])+int(start["fn"])!=int(stop["tp"])+int(stop["fn"]):
                raise ValueError("Different reference")
            old,new = [int(audit[medium,k]["pairs"]) for k in (left,right)]
            same,lost,extra = [int(row[k]) for k in ("common","removed","new")]
            if min(same,lost,extra)<0 or old!=same+lost or new!=same+extra:
                raise ValueError("Pair transition did not balance")


def swiss(x,units,weights):
    u = keyed(units,"medium","cell","unit")
    n = weights.shape[1]
    if (len(u)!=n*len(STRATA)*len(CELLS) or n!=18
            or np.any(weights.sum(axis=1)!=n) or np.any(weights<0)):
        raise ValueError("Unbalanced SwissTrees panel")
    axes = list(product(STRATA,CELLS))
    counts = np.array([[[int(u[m,k,str(i)][f]) for f in ("tp","fp","fn")] for m,k in axes]
                       for i in range(n)])
    if counts.min()<0 or np.any(np.ptp(counts[:,:,0]+counts[:,:,2],axis=1)):
        raise ValueError("Changed SwissTrees counts")
    raw = score("SwissTrees",counts,None,np.ones((1,n)))[0]
    point = ratio(np.round(raw[:,0],8),np.round(raw[:,1],8))
    for (m,k),est,sums in zip(axes,point,counts.sum(axis=0),strict=True):
        obs = x[m,k,"SwissTrees"]
        for field,v in zip((*METRICS,"tp","fp","fn"),(*est,*sums),strict=True):
            check(obs[field],v,field)
    boot = score("SwissTrees",counts,None,weights)
    return dict(zip(axes,np.moveaxis(boot,1,0),strict=True))


def effects(x,units,n=20000):
    weights = np.random.default_rng(SEED).multinomial(18,np.full(18,1/18),size=n)
    boot = swiss(x,units,weights)
    for end in ENDPOINTS:
        points = {m:terms({k:np.array(values(x[m,k,end])) for k in CELLS}) for m in STRATA}
        intervals = {m:terms({k:boot[m,k] for k in CELLS}) for m in STRATA}
        for medium in ("active","inactive","average","difference"):
            def estimate(data,k):
                if medium in STRATA:
                    return data[medium][k]
                a,b = (data[m][k] for m in ("active","inactive"))
                return (a+b)/2 if medium=="average" else b-a
            for key in points["active"]:
                point = estimate(points,key)
                bins = [{} for _ in METRICS]
                if end=="SwissTrees":
                    lo,hi = np.quantile(estimate(intervals,key),[.025,.975],axis=0)
                    bins = [dict(units=18,seed=SEED,draws=n,low=a,high=b) for a,b in zip(lo,hi,strict=True)]
                for name,v,bounds in zip(METRICS,point,bins,strict=True):
                    yield dict(endpoint=end,medium=medium,contrast=key,metric=name,delta=v,**bounds)


def run():
    x = keyed(records("R824_scores"),"medium","cell","endpoint")
    verify_cells(x,keyed(records("R824_moves"),"medium","endpoint","contrast"),
                 keyed(records("R824_audit"),"medium","cell"),keyed(records("R800_audit"),"policy"),
                 keyed(records("R800_scores",layer="delivered"),"policy","endpoint"))
    result = list(effects(x,records("R824_units")))
    old = keyed(records("R801_effects",layer="delivered"),"endpoint","contrast","metric")
    for row in result:
        if row["contrast"]=="total" and row["medium"] in ("average","difference"):
            kind = "large" if row["medium"]=="average" else "interaction"
            check(row["delta"],old[row["endpoint"],kind,row["metric"]]["delta"],kind)
    table(HERE/"R825_effects.tsv",result)
