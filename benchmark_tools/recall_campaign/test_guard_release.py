import pytest

from common import HERE,read
import guard_freeze
import guard_fresh
import guard_suites
from validation_register import records


@pytest.mark.parametrize("mode",["seq","phy"])
def test_require_each_fingerprint(mode):
    row, = records("R179_records",run=guard_fresh.TARGET[mode])
    actual = dict(row,recovery=True,pilot=False)
    guard_fresh.matches(actual,row)
    for col in guard_fresh.SAME:
        with pytest.raises(ValueError):
            guard_fresh.matches(dict(actual,**{col:"other"}),row)
    with pytest.raises(ValueError):
        guard_fresh.matches(dict(actual,pilot=True),row)


def test_compare_programs():
    a = read(HERE/"R540_frozen.json")
    first = dict(a,status="validation")
    names = list(guard_freeze.same(first,a))
    assert sum(x["rank_check"] for x in names)==2
    with pytest.raises(ValueError):
        list(guard_freeze.same(first,dict(a,app="changed")))
    with pytest.raises(ValueError):
        list(guard_freeze.same(first,dict(a,files=dict(a["files"],**{"compact_recovery.py":"x"}))))


def test_suite_scopes():
    for tag in ("unit","int","py"):
        pre,opts = guard_suites.command("R960",tag)
        assert "--import-mode=importlib" in pre
        assert ("-k" in opts)==(tag=="py")
        assert "--cov" in opts
        assert any(("r960"+tag+".coverage.json") in q for q in opts)


def rows():
    for name in ("none","primary","secondary","single","both"):
        for route,total in (("compact",48),("sparse",60)):
            for failure in (["agree"] if name=="none" else ["agree","conflict"]):
                n = total if name!="none" else total-36
                for arm in ("fallback","jit"):
                    yield dict(origin=name,route=route,comparisons=n,dataset=arm,case=failure,proof="a"*64)


def test_signatures():
    sample = list(rows())
    guard_freeze.agreement(sample)
    with pytest.raises(ValueError):
        guard_freeze.agreement(sample[1:])
    for key,value in (("proof","b"*64),("comparisons",1)):
        with pytest.raises(ValueError):
            guard_freeze.agreement([dict(sample[0],**{key:value}),*sample[1:]])
