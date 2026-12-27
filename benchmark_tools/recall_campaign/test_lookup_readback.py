import json

from lookup_readback import compare,exact


def test_no_approximate_parity():
    a = dict(tested=20,matching=20,choices=0,score_differences=0,evalue_differences=0,
             passed=10,shared=10,lost=0,gained=0)
    assert exact(a)
    for k in a:
        assert not exact(dict(a,**{k:a[k]+1}))


def test_counts_are_not_profile_identity(tmp_path):
    path = tmp_path/"s.json"
    path.write_text(json.dumps(dict(before=["x"],after=["y"],profiles=[1,3])))
    out = compare(path,["x"],[1,9])
    assert not out["state_equal"] and out["profiles_differ"]==1
    assert compare(path,["x"],[1,3,2])["profiles_differ"]==1
