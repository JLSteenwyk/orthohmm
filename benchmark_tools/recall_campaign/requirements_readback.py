"""R1005. Recompute every signed change, rank decision and joint gate by paired draw."""
from collections import Counter
from hashlib import sha256
from math import isclose

import numpy as np

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records


METHODS = ("OrthoHMM2-Seq","OrthoHMM2-Phy")
PANELS = ("R002","R135")
AXES = ("OrthoBench","VGNC","SwissTrees","TreeFam-A","Three Kingdoms")
MEASURES = ("precision","recall","f1")
N = 20_000


def sample(rows,methods,w,n,swiss):
    """Stack methods first, integrate within rows; no use of R695 aggregation."""
    q = np.zeros((len(methods),3,n))
    weights = np.zeros(n)
    for i,k in enumerate(methods):
        for j in range(n):
            cell = rows[k,str(j)]
            q[i,:,j] = [float(cell[y]) for y in ("tp","fp","fn")]
            if not i:
                weights[j] = float(cell["weight"])
            if weights[j]!=float(cell["weight"]):
                raise ValueError("Different weights")
    if len(rows)!=n*len(methods) or np.any(weights<=0):
        raise ValueError("Grid")
    if swiss:
        a = np.stack([(q[:,0]+2)/(q[:,0]+q[:,j]+4) for j in (1,2)],axis=1)
        rates = np.round(np.einsum("mtn,bn->bmt",a,w,optimize=False)/n,8)
    else:
        counts = np.einsum("mtn,bn->bmt",q,w*weights,optimize=False)
        denom = counts[:,:,0,None]+counts[:,:,1:]
        rates = np.divide(counts[:,:,0,None],denom,out=np.zeros_like(denom),where=denom>0)
    p,r = rates.transpose(2,0,1)
    f = np.divide(2*p*r,p+r,out=np.zeros_like(p),where=p+r>0)
    return np.concatenate((rates,f[:,:,None]),axis=2)


def inputs():
    initial = keyed(records("R273b_points"),"panel","method","endpoint")
    names = sorted({k for p,k,_ in initial if p=="R002"})
    if len(names)!=10:
        raise ValueError("Competitor grid")
    arrays = np.empty((N,2,5,10,3))
    sha = sha256()
    units = records("R668_units")
    other = records("R694b_units")
    # Direct spawn keys and single draws, rather than the original blocked generator.
    sizes = {0:70,2:18,4:255}
    for j,e in enumerate(AXES):
        if j in sizes:
            seed = np.random.SeedSequence(61126,spawn_key=(j//2,))
            rng = np.random.default_rng(seed)
            n = sizes[j]
            w = rng.multinomial(n,[1/n]*n,size=N)
            sha.update(w.astype("<i4").tobytes())
        for i,arm in enumerate(PANELS):
            if j not in sizes:
                for k,name in enumerate(names):
                    arrays[:,i,j,k,:] = [float(initial[arm,name,e][v]) for v in MEASURES]
                continue
            source = units if i else [r for r in units if r["configuration"] not in METHODS]+other
            rows = keyed([r for r in source if r["endpoint"]==e],"configuration","index")
            arrays[:,i,j,:,:] = sample(rows,names,w,n,j==2)
    if not np.isfinite(arrays).all():
        raise ValueError("Nonfinite")
    return arrays,names,sha.hexdigest()


def order(f,index):
    z = f[...,index,None]
    low = np.count_nonzero(f>z,axis=-1)+1
    high = np.count_nonzero(f>=z,axis=-1)
    return ((low+high)/2).sum(axis=-1)


def checks(array,names):
    n = len(array)
    sign = np.zeros((n,2,5,3),np.int8)
    flags = np.zeros((n,2,12),bool)
    summaries = {}
    patterns = [[] for _ in range(n)]
    for j,k in enumerate(METHODS):
        idx = names.index(k)
        before,after = array[:,0,:,idx],array[:,1,:,idx]
        change = after-before
        sign[:,j] = (after>before).astype(np.int8)-(after<before).astype(np.int8)
        ranking = order(array[...,2],idx)
        better_rank = ranking[:,1]<ranking[:,0]
        better_mean = after[:,:,2].sum(axis=1)>before[:,:,2].sum(axis=1)
        gains = change[:,:,1]>=.02
        special = gains[:,:3].sum(axis=1)>0
        good = ~np.any(sign[:,j]<0,axis=1)
        p,r,f = good.T
        perfect = after[:,-1,0]==1
        substantive = special & (np.count_nonzero(gains,axis=1)>1)
        all_points = np.logical_and.reduce([p,f,perfect,substantive,better_mean,better_rank])
        columns = [p,r,f,perfect,substantive,better_mean,better_rank,p&f,better_mean&better_rank,
                   all_points,p&r&f,all_points&r]
        flags[:,j] = np.column_stack(columns)
        for a,e in enumerate(AXES):
            for b,v in enumerate(MEASURES):
                summaries[k,e,v] = change[:,a,b]
        removed = np.sum((sign[:,j]<0).transpose(0,2,1)*np.array([1,2,4,8,16]),axis=2)
        bits = np.column_stack([removed,substantive,better_mean,better_rank]).astype(int)
        for x,z in zip(patterns,bits.tolist(),strict=True):
            x.extend(z)
    return sign,flags,summaries,Counter(tuple(x) for x in patterns)


def resulting():
    array,names,weights = inputs()
    sign,flags,differences,patterns = checks(array,names)
    s = sha256(sign.tobytes()).hexdigest()
    f = sha256(flags.astype("i1").tobytes()).hexdigest()
    data = records("R1004_patterns")
    cols = [k for k in data[0] if k!="draws"]
    if (len(data)!=len(patterns) or sum(int(r["draws"]) for r in data)!=N or
            any(patterns.pop(tuple(int(r[k]) for k in cols))!=int(r["draws"]) for r in data)):
        raise ValueError("Endpoint patterns differ")
    rates = keyed(records("R1004_rates"),"configuration","endpoint","metric")
    if len(rates)!=30:
        raise ValueError("Grid size")
    control = keyed(records("R493_deltas"),"mode","endpoint")
    for (name,e,v),change in differences.items():
        r = rates[name,e,v]
        ref = control[name.rsplit("-",1)[1].lower(),e][v+"_delta"]
        fixed = e in ("VGNC","TreeFam-A")
        values = (np.count_nonzero(change<0),np.count_nonzero(change==0),np.count_nonzero(change>0))
        if (int(r["draws"])!=N or int(r["fixed"])!=fixed or
                not isclose(float(ref),float(r["point"]),rel_tol=0,abs_tol=1e-12) or
                values!=tuple(int(r[k]) for k in ("lower","equal","higher"))):
            raise ValueError("Different rates for "+name+" "+e+" "+v)
        for q,key in ((2.5,"low"),(50,"median"),(97.5,"high")):
            if fixed:
                if r[key]!="NA" or not np.all(change==float(r["point"])):
                    raise ValueError("Fixed endpoint")
            elif not isclose(float(r[key]),np.percentile(change,q),rel_tol=0,abs_tol=1e-12):
                raise ValueError("Different interval")
    points = keyed(records("R1004_joint"),"configuration")
    keys = ("precision","recall","f1","busco","substantial","higher_mean","better_rank",
            "precision_f1","mean_and_rank","requirements","all_rates","requirements_and_recall")
    for x,a in zip((*METHODS,"both"),(flags[:,0],flags[:,1],flags[:,0]&flags[:,1]),strict=True):
        row = points.pop((x,))
        if ([int(row[k]) for k in keys]!=a.sum(axis=0).tolist() or
                (weights,s,f)!=(row["weights_sha"],row["sign_sha"],row["flags_sha"])):
            raise ValueError("Joint requirements")
        yield dict(configuration=x,paired_draws=N,observed_patterns=len(data),
                   decisions=len(keys)*N,requirements=int(a[:,9].sum()),weights_sha=weights,
                   sign_sha=s,flags_sha=f)
    if points:
        raise ValueError("Unexpected configuration")


def run():
    table(HERE/"R1005_checks.tsv",list(resulting()))


if __name__=="__main__":
    run()
