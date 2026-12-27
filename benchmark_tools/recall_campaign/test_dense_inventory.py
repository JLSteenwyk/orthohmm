import pytest

from dense_inventory import series
from dense_errors import draws, index, summarize


def test_duplicate_or_missing_execution():
    a = {"size":"50","mode":"phy"}
    group = [("50","phy")]
    assert series([a],"size mode",group)[group[0]]==a
    for raw in ([],[a,a],[dict(a,mode="seq")]):
        with pytest.raises(ValueError):
            series(raw,"size mode",group)


def test_explain_additions_by_source_and_stem():
    tag = dict(seed="73265301",scope="shared48",taxa="48")
    r = dict(**tag,event="added",channel="hmm_complement",mixed="False")
    start = dict(r,tp=0,fp=3,relation="different",stem="0.03")
    correct = dict(r,tp=2,fp=0,relation="same",stem="0.3")
    unrelated = dict(r,tp=0,fp=1,relation="unrelated",stem="NA",mixed="True")
    removed = dict(correct,event="removed",channel="same_source")
    data = [start,correct,unrelated,removed]
    controls = [dict(**tag,mode="phy",contrast="vs_control",added_tp=2,added_fp=4,lost_tp=2,removed_fp=0)]
    reports = list(summarize(*index(data,controls),draws(n=100)))
    top, = [v for v in reports if v["scope"]=="shared48" and v["taxa"]==48
            and v["channel"]=="all" and v["mixed"]=="all"]
    assert top["short_cross_fp"]==3 and top["unrelated_fp"]==1 and top["long_tp"]==2
    assert top["active"]==1 and top["mean_active_ppv"]==top["pooled_ppv"]==1/3
    assert all(r["pooled_ppv"] is None for r in reports if not r["active"])
    for change in (dict(tp=1),dict(stem="NA"),dict(mixed=""),dict(fp=2)):
        with pytest.raises(ValueError):
            index([dict(start,**change),*data[1:]],controls)
