"""R1041. Resample complete references, not pairs or individually assigned genes."""
from collections import defaultdict
from math import comb, fsum

import numpy as np

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records


METRICS = ("pair_precision","pair_recall","precision","recall")
TOL = 1e-12
DRAWS = 20000
SEED = 10381228


def family_matrix(size,cells,omit):
    groups = defaultdict(list)
    for row in cells:
        i,a,b,u = (int(row[k]) for k in ("unit","hit","size","masked"))
        if i not in size or not 1<=a<=size[i] or u<0 or b-u<a:
            raise ValueError("Invalid group intersection")
        if not omit or b!=1:
            groups[i].append((a,b-u))
    result = []
    for i,n in sorted(size.items()):
        parts = groups[i]
        m = sum(a for a,b in parts)
        if m>n or n<2:
            raise ValueError("Invalid family size")
        tp = sum(comb(a,2) for a,b in parts)
        fp = sum(a*(b-a) for a,b in parts)
        gene_p = fsum(a*a/b for a,b in parts)/m if m else 0.
        gene_r = sum(a*a for a,b in parts)/(m*n) if m else 0.
        result.append([tp/(n-1),(tp+fp)/(n-1),n/2,n*gene_p,n*gene_r,n])
    return np.array(result)


def samples(n,reps=DRAWS,seed=SEED):
    draw = np.random.Generator(np.random.PCG64(seed))
    choices = draw.integers(n,size=(reps,n))
    weights = np.zeros((reps,n),dtype=np.int64)
    np.add.at(weights,(np.arange(reps)[:,None],choices),1)
    if not np.all(weights.sum(axis=1)==n):
        raise ValueError("Incomplete draw")
    return np.vstack((np.ones((1,n),dtype=np.int64),1-np.eye(n,dtype=np.int64),weights))


def scores(families,weights):
    tp,predicted,available,gp,gr,n = np.einsum("ij,jk->ik",weights,families).T
    if (np.any(n<=0) or np.any(predicted<tp) or np.any(tp<0)
            or not np.all(np.isfinite(families)) or not np.all(np.isfinite(weights))):
        raise ValueError("Invalid counts or weights")
    out = dict(pair_precision=np.divide(tp,predicted,out=np.zeros_like(predicted),where=predicted>0),
               pair_recall=tp/available,precision=gp/n,recall=gr/n)
    if any(np.min(x)<-TOL or np.max(x)>1+TOL for x in out.values()):
        raise ValueError("Invalid measurement")
    return out


def interval(values):
    return tuple(float(x) for x in np.quantile(values,[.025,.975],method="linear"))


def signs(x):
    return dict(positive=int(np.sum(x>TOL)),negative=int(np.sum(x< -TOL)),
                tied=int(np.sum(np.abs(x)<=TOL)))


def reversal(pair,gene):
    return dict(pair_up_gene_down=int(np.sum((pair>TOL)&(gene< -TOL))),
                pair_down_gene_up=int(np.sum((pair< -TOL)&(gene>TOL))))


def summaries(method,mode,matrices,weights):
    n = len(matrices[0])
    full,leave,boot = 0,slice(1,n+1),slice(n+1,None)
    label = dict(configuration=method,singletons=mode)
    old,new = (scores(m,weights) for m in matrices)
    counts = []
    delta = {}
    for k in METRICS:
        delta[k] = d = new[k]-old[k]
        lo,hi = interval(d[boot])
        counts.append(dict(**label,metric=k,control=old[k][full],recovery=new[k][full],
                           change=d[full],low=lo,high=hi,samples=d[boot].size,**signs(d[boot]),
                           leave_min=d[leave].min(),leave_max=d[leave].max()))
    joint = []
    for desc,subset in (("bootstrap",boot),("omit_one",leave)):
        pair = delta["pair_precision"][subset]
        gene = delta["precision"][subset]
        joint.append(dict(**label,analysis=desc,total=len(pair),
                          **{"pair_"+k:v for k,v in signs(pair).items()},
                          **{"gene_"+k:v for k,v in signs(gene).items()},
                          **reversal(pair,gene)))
    return counts,joint


def facts(method,matrices):
    base,new = matrices
    p0,p1 = (scores(m,np.eye(len(m),dtype=int)) for m in matrices)
    parts = records("R1039_anchors",configuration=method)
    units = defaultdict(set)
    for r in parts:
        i = int(r["unit"])
        a,e,x,y = [int(r[k]) for k in ("old_hit","old_out","new_hit","new_out")]
        if x*e<a*y:
            units["lost"].add(i)
        if x*e>a*y:
            units["gained"].add(i)
        if x>a:
            units["more_reference"].add(i)
        if y>e:
            units["more_outside"].add(i)
        if y<e:
            units["fewer_outside"].add(i)
    gene = p1["precision"]-p0["precision"]
    if (not {i+1 for i in np.flatnonzero(gene< -TOL)}<=units["lost"] or
            not {i+1 for i in np.flatnonzero(gene>TOL)}<=units["gained"]):
        raise ValueError("Inconsistent family directions")
    return dict(configuration=method,families=len(base),
                **{k:len(units[k]) for k in ("lost","gained","more_reference","more_outside","fewer_outside")},
                **{"net_gene_precision_"+k:v for k,v in signs(gene).items()})


def verify(method,mode,estimates,summary,components,source):
    totals = summary.pop((method,mode))
    parts = [components.pop((method,mode,a,b)) for a in ("lower","same","higher")
             for b in ("lower","same","higher")]
    for k in ("anchors","purity_gained","purity_lost","old_singletons","new_singletons",
              "via_true","via_false",*METRICS):
        check(totals[k],fsum(float(r[k]) for r in parts),k)
    for r in parts:
        check(float(r["via_true"])+float(r["via_false"]),r["pair_precision"],"contributions")
    for r in estimates:
        k = r["metric"]
        for arm in ("control","recovery"):
            check(r[arm],source[method,arm,mode][k],arm)
        check(r["change"],totals[k],k)


def run():
    sizes = {int(r["unit"]):int(r["n"]) for r in records("R1033_families")}
    if sorted(sizes)!=list(range(1,71)) or sum(sizes.values())!=1895:
        raise ValueError("Reference coverage")
    source = keyed(records("R1034_scores"),"configuration","arm","singletons")
    summary = keyed(records("R1040_changes"),"configuration","singletons")
    parts = keyed(records("R1040_components"),"configuration","singletons","hit_direction","out_direction")
    weights = samples(len(sizes))
    bands,sign_count,groups = [],[],[]
    for method in ("OrthoHMM2-Seq","OrthoHMM2-Phy"):
        cells = [records("R1033_cells",configuration=method,arm=k) for k in ("control","recovery")]
        for mode in ("retain","omit"):
            matrices = [family_matrix(sizes,c,mode=="omit") for c in cells]
            measures,paired = summaries(method,mode,matrices,weights)
            verify(method,mode,measures,summary,parts,source)
            bands.extend(measures)
            sign_count.extend(paired)
            if mode=="retain":
                groups.append(facts(method,matrices))
    if parts or summary:
        raise ValueError("Unverified contribution")
    table(HERE/"R1041_intervals.tsv",bands)
    table(HERE/"R1041_signs.tsv",sign_count)
    table(HERE/"R1041_scope.tsv",groups)
