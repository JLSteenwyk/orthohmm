"""Toy cohort with known transfer, abstention and no change due to sampling."""
from itertools import product

import numpy as np
import pytest
from broad_audit import contrasts,observe
import broad_report as report


def sample():
    scores,deltas,signals,events = [],[],[],[]
    base = {("a","b"),("c","d")}
    truth = base,dict(a="A",b="B",c="A",d="B"),[["a","b"],["c","d"]]
    refs = {n:{x:truth for x in report.SCOPES} for n in report.SIZES}
    for i,seed in enumerate(report.SEEDS):
        calls = {}
        for n,scope in product(report.SIZES,report.SCOPES):
            tag = dict(seed=seed,taxa=n,scope=scope)
            for mode,arm in product(report.MODES,report.ARMS):
                key = n,scope,mode,arm
                inactive = mode=="phy" and i==3 and arm!="of"
                st = "no_eligible_markers" if inactive else "complete"
                pairs = None if inactive else (base if arm=="recovery" else {("a","b")})
                r = observe(dict(**tag,mode=mode,arm=arm,status=st),truth,pairs,truth[-1])
                scores.append({k:str(v) if v is not None else "NA" for k,v in r.items()})
                calls[key] = pairs
            if i!=3:
                common = dict(**tag,tp=1,fp=0,directions=2,unlabelled=0,predicted=1)
                signals.extend([dict(common,before="native_high",after="native_high"),
                                dict(common,before="none",after="hmm_island")])
                events.append(dict(**tag,event="added",channel="hmm_island",tp=1,fp=0))
        deltas.extend(contrasts(calls,refs,seed))
    return scores,deltas,signals,events


def test_known_gains():
    scores,paired,raw,events = sample()
    frame = report.data(scores)
    w = report.draws(n=64)
    levels = list(report.comparisons(frame,w))
    changes = list(report.changes(frame,paired,w))
    evidence = list(report.support(raw,events,paired,frame,w))
    for r in levels:
        if r["contrast"].startswith(("boundary","step")):
            assert r["mean"]==r["low"]==r["high"]==0
        if r["contrast"]=="vs_control" and r["measure"]=="recall":
            assert r["n"]==(8 if r["mode"]=="seq" else 7)
            assert r["mean"]==.5
        if r["contrast"]=="vs_control" and r["mode"]=="phy" and r["measure"]=="attempt_recall":
            assert r["n"]==8 and r["mean"]==7/16
    assert all(r["mean"]==1 for r in changes if r["measure"]=="added_tp" and r["contrast"]=="vs_control")
    for r in evidence:
        if r["source"]=="hmm_island" and r["event"]=="added":
            assert r["mean"]==1 and r["complete"]==r["n"]==r["primary_2"]==7
        elif r["source"]=="hmm_complement":
            assert r["mean"] is None and r["valid_draws"]==0
    with pytest.raises(ValueError):
        report.data(scores[:-1])
    with pytest.raises(ValueError):
        list(report.support(raw,events[:-1],paired,frame,w))
    with pytest.raises(ValueError):
        list(report.changes(frame,[*paired,paired[1]],w))


def test_increment_and_resampling():
    assert report.boundary([1,4,7,10])==0
    assert report.boundary([1,4,9,12])==2
    assert report.boundary([10,9,4,1])==-3
    weights = report.draws(n=200)
    x = np.full(8,np.nan)
    x[2] = .7
    result = report.describe(weights,x)
    assert result["n"]==1 and 0<result["valid_draws"]<200
    assert np.isclose(result["mean"],.7)
    assert np.all(weights==report.draws(n=200))
