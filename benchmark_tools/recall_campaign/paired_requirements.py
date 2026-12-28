"""R1004. Paired benchmark changes are not simultaneous guard frequencies."""
from collections import Counter
from hashlib import sha256

import numpy as np

import aggregate_stability as prior
from common import HERE, digest
from endpoint_tables import keyed, values
from matched_frontiers import ENDPOINTS as VARIABLE, METRICS, OURS, score
from panel import ENDPOINTS
from report import table
from validation_register import records


LOCK = "9aa6e818d8ad3f4379f6d6005e2bce4f31584bac1936c00f8b51145aeb389c7c"
FLAGS = ("precision","recall","f1","busco","substantial","higher_mean","better_rank",
         "precision_f1","mean_and_rank","requirements","all_rates","requirements_and_recall")


def compare(delta,after,mean,rank):
    """Axes: draw, mode, endpoint, rate. Endpoints in manuscript order."""
    if (delta.ndim!=4 or delta.shape[1:]!=(2,5,3) or not len(delta)
            or not all(np.isfinite(x).all() for x in (delta,after,mean,rank))
            or after.shape!=delta.shape or mean.shape!=delta.shape[:2] or rank.shape!=mean.shape):
        raise ValueError("Panel shape")
    p,r,f = np.moveaxis(np.all(delta>=0,axis=2),-1,0)
    perfect = after[:,:,4,0]==1
    gain = delta[:,:,:,1]>=.02
    substantial = gain[:,:,:3].any(axis=-1)&(gain.sum(axis=-1)>=2)
    complete = p&f&perfect&substantial&(mean>0)&(rank<0)
    return np.stack((p,r,f,perfect,substantial,mean>0,rank<0,p&f,(mean>0)&(rank<0),
                     complete,p&r&f,complete&r),axis=-1)


def signs(delta,flags):
    if flags.shape!=(len(delta),2,len(FLAGS)) or flags.dtype!=bool:
        raise ValueError("Flag shape")
    sign = np.sign(delta).astype(np.int8)
    return sha256(sign.tobytes()).hexdigest(),sha256(flags.astype(np.int8).tobytes()).hexdigest()


def sample(names,points):
    base = np.array([[[values(points[p,m,e]) for m in names] for e in ENDPOINTS]
                     for p in prior.ARMS.values()])
    result = np.broadcast_to(base,(prior.N,*base.shape)).copy()
    data,old = records("R668_units"),records("R694b_units")
    control = [i if k not in OURS else len(names)+OURS.index(k) for i,k in enumerate(names)]
    streams = np.random.SeedSequence(61126).spawn(3)
    weighted = sha256()
    for ep,rng in zip(VARIABLE,streams,strict=True):
        j = ENDPOINTS.index(ep)
        counts,w = prior.frame(ep,data,old,names)
        def both(draws):
            rates = score(ep,counts,w,draws)
            if ep=="SwissTrees":
                p,r = [np.round(rates[:,:,i]*len(w)/draws.sum(axis=1)[:,None],8) for i in (0,1)]
                rates = prior.ratio(p,r)
            return np.stack((rates[:,control],rates[:,:len(names)]),axis=1)
        chk = both(np.ones((1,len(w))))[0]
        if not np.allclose(chk,base[:,j],rtol=0,atol=1e-11):
            raise ValueError("Wrong scores for "+ep)
        start = 0
        for chunk in prior.draws(rng,len(w),prior.N):
            weighted.update(np.asarray(chunk,dtype="<i4").tobytes())
            result[start:start+len(chunk),:,j] = both(chunk)
            start += len(chunk)
        if start!=prior.N:
            raise ValueError("Incomplete resampling")
    return base,result,weighted.hexdigest()


def paired():
    points = keyed(records("R273b_points"),"panel","method","endpoint")
    totals = keyed(records("R493_methods"),"panel","configuration")
    names = sorted(k for arm,k in totals if arm=="recovery")
    baseline,stats,_ = prior.controls(points,totals,names)
    base,draws,sha = sample(names,points)
    if not np.array_equal(baseline,base[...,2]):
        raise ValueError("Wrong original F1 panel")
    summary,_ = prior.summarize(draws[...,2])
    expected = keyed(records("R695_changes",other="control"),"configuration","metric")
    where = [names.index(m) for m in OURS]
    shifts = np.take(summary[:,1]-summary[:,0],where,axis=1)
    for i,k in enumerate(OURS):
        for j,metric in enumerate(prior.METRICS):
            delta = shifts[:,i,j]
            observed = stats[1,where[i],j]-stats[0,where[i],j]
            gain = -delta if metric=="mean_rank" else delta
            r = expected.pop((k,metric))
            fields = dict(**prior.interval(delta),delta=observed,better=(gain>0).mean(),
                          tied=(gain==0).mean(),worse=(gain<0).mean())
            if (int(r["draws"])!=len(delta) or
                    any(abs(float(r[key])-v)>1e-12 for key,v in fields.items())):
                raise ValueError("Different aggregate draws")
    if expected:
        raise ValueError("Unexpected contrasts")
    point = np.take(base[1]-base[0],where,axis=1).swapaxes(0,1)
    after = np.take(draws[:,1],where,axis=2).swapaxes(1,2)
    delta = after-np.take(draws[:,0],where,axis=2).swapaxes(1,2)
    return point,delta,compare(delta,after,shifts[:,:,0],shifts[:,:,3]),sha


def summaries(point,delta,flags,sha):
    rates,totals,patterns = [],[],[]
    d,gate = signs(delta,flags)
    for i,name in enumerate(OURS):
        for j,e in enumerate(ENDPOINTS):
            for k,metric in enumerate(METRICS):
                change = delta[:,i,j,k]
                fixed = e not in VARIABLE
                if fixed and not np.all(change==point[i,j,k]):
                    raise ValueError("Fixed endpoint varied")
                limits = dict(low=None,median=None,high=None) if fixed else prior.interval(change)
                rates.append(dict(configuration=name,endpoint=e,metric=metric,point=point[i,j,k],
                                  fixed=int(fixed),draws=len(delta),lower=int((change<0).sum()),
                                  equal=int((change==0).sum()),higher=int((change>0).sum()),**limits))
    # Each mask uses manuscript endpoint order with OrthoBench in the lowest bit.
    lost = ((delta<0)*(1<<np.arange(5))[:,None]).sum(axis=2)
    outcomes = np.concatenate([lost,flags[:,:,4:7].astype(int)],axis=-1)
    counts = Counter(map(tuple,outcomes.reshape(len(delta),-1).tolist()))
    for key,n in sorted(counts.items()):
        labels = [mode+"_"+k for mode in ("seq","phy")
                  for k in ("p_loss","r_loss","f_loss","substantial","mean_gain","rank_gain")]
        patterns.append(dict(**dict(zip(labels,key,strict=True)),draws=n))
    for k,matrix in zip((*OURS,"both"),(flags[:,0],flags[:,1],flags.all(axis=1)),strict=True):
        summary = dict(zip(FLAGS,matrix.sum(axis=0).tolist(),strict=True))
        totals.append(dict(configuration=k,draws=len(delta),**summary,weights_sha=sha,sign_sha=d,flags_sha=gate))
    return rates,totals,patterns


def run():
    if digest(HERE/"PAIRED_REQUIREMENTS.md")!=LOCK:
        raise ValueError("Protocol")
    for name,rows in zip(("rates","joint","patterns"),summaries(*paired()),strict=True):
        table(HERE/("R1004_"+name+".tsv"),rows)


if __name__=="__main__":
    run()
