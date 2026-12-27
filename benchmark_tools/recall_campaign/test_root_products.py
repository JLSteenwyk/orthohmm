import pytest
import root_products as r


def test_coherent_root_refinement():
    owners = dict.fromkeys("abcde","test")
    a = r.partition(["abc","de"],owners)
    b = r.partition(["a","cb","ed"],owners)
    assert r.changed(a,b)==dict(official_groups=2,root_groups=3,split=1,affected=3)
    assert r.changed(b,b)["affected"]==0
    with pytest.raises(ValueError,match="crosses"):
        r.changed(b,a)
    with pytest.raises(ValueError,match="exhaustive"):
        r.partition(["abc","cd","e"],owners)


def test_root_order_and_source(tmp_path):
    file = tmp_path/"roots.tsv"
    prefix = "root_hog\tsource_family\tgenes\nRootHOG0000000\tf\tA,B\n"
    file.write_text(prefix)
    assert list(r.root_blocks(file))==[["A","B"]]
    file.write_text(prefix+"RootHOG0000002\tf\tC\n")
    with pytest.raises(ValueError,match="inconsistent"):
        list(r.root_blocks(file))
