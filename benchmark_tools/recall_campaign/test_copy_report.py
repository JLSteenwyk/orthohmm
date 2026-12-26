import pytest
from copy_report import summarize,assess,ORDER,ENDPOINTS,CONDITIONS


def test_incomplete_histories_stay_out_of_combined_summary():
    attempts = [dict(condition=c,seed=1,status="complete") for c in CONDITIONS]
    attempts.extend([dict(condition=CONDITIONS[0],seed=2,status="complete"),
                     dict(condition=CONDITIONS[1],seed=2,status="disconnected")])
    scores = [dict(condition=a["condition"],seed=a["seed"],experiment=x,endpoint=k,
                 precision=.9,recall=.9,f1=.9,d_precision=0.,d_recall=.02,d_f1=.01,d_tp=2,d_fp=0)
              for a in attempts if a["status"]=="complete" for x in ORDER for k in ENDPOINTS]
    out = summarize(scores,attempts)
    assert len(out)==54
    assert all(r["cases"]==2 and r["seeds"]==1 for r in out if r["condition"]=="both")
    assert all(r["seeds"]==2 for r in out if r["condition"]==CONDITIONS[0])
    for bad in (scores[:-1],scores+scores[:1]):
        with pytest.raises(ValueError):
            summarize(bad,attempts)
    assert not summarize([],attempts[-1:])


def test_prior_score_must_match_reference_pairs():
    with pytest.raises(ValueError):
        assess({1},{1},{1},dict(endpoint="native"),dict(tp=2))
