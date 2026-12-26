import pytest

from timing_statistics import MEASURES,contrasts,spread,summaries,historical,stages


def example(arm,block,a,b):
    return dict(block=block,size=4,mode="phy",position=a,arm=arm,job=block+arm,run=block+arm,
                added_stage_wall_s=1.,added_stage_cpu_s=2.,**dict.fromkeys(MEASURES,b))


def test_complete_pairs_only_no_imputation_or_archival_pairing():
    commands=[example("control","A",1,100.),example("candidate","A",2,115.),
              example("candidate","B",1,5.)]
    prior=[]
    for b in "ABC":
        for t in ("of-phy","of-seq","new-phy"):
            prior.append(dict(method=t,size=4,**dict.fromkeys(MEASURES,60.)))
    pairs,ratios=contrasts(commands)
    assert len(pairs)==len(ratios)==5
    assert all(r["median_over_10pct"] and r["mad"] is None for r in ratios)
    estimates=historical(summaries(commands,prior))
    assert len(estimates)==15 and all(r["unpaired_archive_over_recovery"]==1 for r in estimates)
    assert all(r["n_recovery"]==2 and r["n_archive"]==3 for r in estimates)
    with pytest.raises(ValueError,match="Duplicate"):
        contrasts(commands*2)
    with pytest.raises(ValueError,match="three archived"):
        historical(summaries(commands,prior[1:]))


def test_mad_and_resource_share():
    assert spread([8,10,31])==dict(n=3,median=10,minimum=8,maximum=31,mad=2)
    c=[example("candidate","A",2,100.)]
    trace=dict(job="Acandidate",run="Acandidate",stage="search",seconds=65,cpu_s=80.)
    stats=stages(c,[trace])
    assert [s["median"] for s in stats if s["metric"]=="wall_share"]==[.65]
    with pytest.raises(ValueError,match="Duplicated"):
        stages(c,[trace,trace])
