"""Measure complete natural predictions. This module must not be imported for inference."""
from collections import Counter, defaultdict
from math import isclose
from types import SimpleNamespace

import numpy as np

from benchmark_tools import score_ygob_groups as ygob
import direct_groups
import overlap_check
import overlap_units
import raw_score
import reference
import scores
import standalone_check as cli
from common import frozen, read

RATES = raw_score.RATES
RAW = raw_score.RAW


def check_axes(expected, got, fields=RATES, *, tolerance=0.):
    for key in fields:
        if not isclose(float(expected[key]), float(got[key]), abs_tol=tolerance, rel_tol=0.):
            raise ValueError(f"Disagreement: {key} {expected[key]} != {got[key]}")


def observed(folder):
    path = folder/"out"/cli.CHECKPOINT
    names = (path/"gene_names.txt").read_text().splitlines()
    sp = np.load(path/"gene_to_species.npy")
    if not names or len(set(names))!=len(names) or sp.shape!=(len(names),) or sp.min()<0:
        raise ValueError("Invalid gene index")
    return names,sp


def dataset(study, owners):
    if study=="ygob":
        names,sp = observed(frozen(study))
        d = SimpleNamespace(names=names,ids={g:i for i,g in enumerate(names)},
                            n=len(names),sp=sp,name=study)
    else:
        d = reference.Dataset(study)
    if d.ids.keys()!=owners.keys():
        raise ValueError("Gene universe differs")
    taxon = {}
    for name,s in zip(d.names,d.sp,strict=True):
        if taxon.setdefault(int(s),owners[name])!=owners[name]:
            raise ValueError("Species assignments differ")
    if len(set(taxon.values()))!=len(taxon) or len(taxon)!=cli.SIZES[study]:
        raise ValueError("Species map not bijective")
    return d


def units(outcome):
    ref = outcome.ref
    weights = ref.weights if ref.name=="OrthoBench" else np.ones(len(outcome.counts))
    return [(*row,w) for row,w in zip(outcome.counts,weights,strict=True)]


def gene_overlap(refs, ids, groups):
    sizes,cells = {},[]
    length = np.bincount(groups)
    for i,(genes,mask) in enumerate(refs,1):
        sizes[i] = len(genes),len(mask)
        called = Counter(int(groups[ids[g]]) for g in genes)
        missing = Counter(int(groups[ids[g]]) for g in mask if g in ids)
        for k,n in sorted(called.items()):
            cells.append(dict(unit=i,n=len(genes),group=k+1,hit=n,size=int(length[k]),
                              masked=missing[k],extra=0))
    rows = {}
    for keep,key in [(True,"retain"),(False,"omit")]:
        metrics = overlap_units.calculate(cells,sizes,True,True,keep)
        double = overlap_check.rates(cells,{i:n for i,(n,_) in sizes.items()},not keep,False,True)
        check_axes(double,metrics,tuple(double),tolerance=1e-14)
        rows[key] = metrics
    if rows["retain"]["counts_sha"]!=rows["omit"]["counts_sha"]:
        raise ValueError("Ignoring singletons changed pair counts")
    return rows


def pillar_score(folder, names, groups):
    partition = defaultdict(list)
    for gene,idx in zip(names,groups,strict=True):
        partition[f"g{int(idx)}"].append(gene)
    truth = read(folder/"reference_groups.json")
    score = ygob.score_groups(partition,truth,names)
    data = [(*(r[k] for k in RAW),1.) for r in score["records"]]
    return score,data


def validate_units(endpoint, data, direct, score):
    if direct["endpoint"]!=endpoint or direct["units"]!=len(data):
        raise ValueError("Different scoring units")
    if raw_score.sufficient(data)!=direct["counts_sha"]:
        raise ValueError(f"{endpoint} per-unit counts differ")
    summary = raw_score.summary(endpoint,data)
    check_axes(summary,direct,(*RAW,*RATES))
    check_axes(summary,score,RAW)
    check_axes(summary,score,RATES,tolerance=1e-14)


def measure(d, study, groups, pairs, direct):
    """Use membership everywhere except the native phylogenetic QfO product."""
    if (groups.shape!=(d.n,) or not np.issubdtype(groups.dtype,np.integer)
            or groups.min()<0 or groups.max()>=d.n):
        raise ValueError("Invalid group index")
    changes,genes,stats = {},{},[]
    if d.name=="ygob":
        score,data = pillar_score(study.folder,d.names,groups)
        changes["YGOB"] = score
        summary = {**score["metrics"],**score["counts"]}
        validate_units("YGOB",data,direct["YGOB"],summary)
        stats.append(dict(endpoint="YGOB",**summary))
    else:
        use_pairs = d.name=="qfo" and pairs is not None
        for ref in d.refs:
            target = scores.Outcome(ref,pairs=pairs) if use_pairs else scores.Outcome(ref,groups=groups)
            changes[ref.name] = target
            validate_units(ref.name,units(target),direct[ref.name],target.summary)
            stats.append(dict(endpoint=ref.name,**{k:target.summary[k] for k in (*RAW,*RATES)}))
        if d.name=="ob":
            refs = list(direct_groups.raw_refs("ob",study.folder,study.manifest))
            genes = gene_overlap(refs,d.ids,groups)
            if genes["retain"]["counts_sha"]!=direct["OrthoBench"]["counts_sha"]:
                raise ValueError("Gene overlap and pair scorers disagree")
    if set(direct)!=set(changes):
        raise ValueError("Endpoints differ")
    for row in stats:
        info = direct[row["endpoint"]]
        row.update(units=info["units"],counts_sha=info["counts_sha"])
    return stats,genes,changes
