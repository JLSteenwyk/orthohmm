import random
import pytest
import dense_cases as d


def test_published_nested_design():
    taxa = [f"t{i:03d}" for i in range(51)]
    for seed in d.SEEDS:
        r = d.nested(taxa,seed)
        assert r[51]==taxa
        assert all(set(r[n])<set(r[n+1]) for n in d.SIZES[:-1])
        assert d.nested(taxa[::-1],seed)==r
    with pytest.raises(ValueError):
        d.nested(taxa,d.SEEDS[-1]+1)


@pytest.mark.parametrize("index", [36,37,38,39])
def test_distinct_lca_and_copy_truth(index):
    seed = d.SEEDS[0]
    tree = d.model.tree(51, random.Random(seed))
    root,owners,pairs,record = d.event(tree,seed,index,"ancient")
    assert {x[1] for x in owners.values()}=={0,1}
    assert record["stem"]==(.03 if index%2==0 else .30)
    assert record["depth"]==3+(index//2)%2
    assert (set(owners),pairs)==d.model.independent(d.model.newick(root,True))


def test_never_replace_or_generate_reserve(tmp_path):
    seed = d.SEEDS[0]
    base = tmp_path/str(seed)
    base.mkdir()
    with pytest.raises(FileExistsError):
        d.generate(tmp_path,seed)
    with pytest.raises(ValueError):
        d.generate(tmp_path,seed-1)
    assert list(tmp_path.iterdir())==[base]
