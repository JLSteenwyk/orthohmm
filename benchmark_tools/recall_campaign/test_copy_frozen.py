from types import SimpleNamespace as Obj
from unittest.mock import Mock
import pytest

import copy_frozen as cf


def source():
    return [dict(source_family="F1",genes="g3,g1"),dict(source_family="F1",genes="g2"),
            dict(source_family="F2",genes="g5,g4")]


def outcomes():
    return [Obj(family_id="F1",root_groups=[("g2",),("g1","g3")]),
            Obj(family_id="F2",root_groups=[("g4","g5")])]


def test_compare_constrained_partition_not_order():
    assert list(cf.with_roots(outcomes(),source())) == outcomes()


@pytest.mark.parametrize("replacement", ["g1", "g2,g1", "g1,g3,g2", "g1,g3,g3"])
def test_changed_roots(replacement):
    table = source()
    table[0]["genes"] = replacement
    with pytest.raises(ValueError,match="constrained groups"):
        list(cf.with_roots(outcomes(),table))


def test_missing_outcome():
    with pytest.raises(ValueError):
        list(cf.with_roots(outcomes()[:-1],source()))


def test_hash_records_confidence_and_order():
    data = [("a","b","medium"), ("c","d","high")]
    assert cf.pair_hash(iter(data))[0]==2
    assert cf.pair_hash(data)!=cf.pair_hash(reversed(data))
    assert cf.pair_hash(data)!=cf.pair_hash([("a","b","high"),data[1]])


def test_infer_observer_consumes_no_rows_and_reuses_only_input_trees(tmp_path):
    raw = tmp_path/"source"
    d = raw/"out"/cf.PHY
    d.mkdir(parents=True)
    (d/cf.tree.FILES[-1]).write_text("source_family\tgenes\n"+"".join(
        r["source_family"]+"\t"+r["genes"]+"\n" for r in source()))
    pairs = [("g1","g3","high"),("g4","g5","high")]
    cache, rule = object(), object()
    recovered = Obj(plan=rule)
    pp = Obj(PhylogenyConfig=Mock(return_value=rule),_load_reusable_raw_trees=Mock(),
             _ordered_pair_rows=Mock(return_value=pairs.copy()))
    def call(_, dest, files, config, threads, *, membership_constraints, recovery):
        assert config is rule and recovery is recovered and threads==4
        target = cf.Path(dest)/cf.PHY
        target.mkdir(parents=True)
        result = pp._load_reusable_raw_trees(target)
        assert result["genes"] is cache
        assert pp._ordered_pair_rows(outcomes())==pairs
    pp.run_phylogeny_stage = call
    info = cf.infer(pp,raw,[],recovered,tmp_path,{"genes":cache},[],4)
    assert info==(2,*cf.pair_hash(pairs))
    assert pp._ordered_pair_rows.call_count==1
    pp._load_reusable_raw_trees.assert_not_called()
