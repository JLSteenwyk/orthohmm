import numpy as np
import taxon_influence as ti


def test_original_rule():
    assert ti.link_rule("phy").cap==200
    assert ti.link_rule("seq").cap==100


def test_archived_schema(monkeypatch,tmp_path):
    base = tmp_path/"results/R0181-ob"
    base.mkdir(parents=True)
    monkeypatch.setattr(ti,"REC",tmp_path)
    monkeypatch.setattr(ti,"HERE",tmp_path)
    table = [{"endpoint":"OrthoBench","mode":"phy","experiment":"single_overlap","f1":.75}]
    ti.table(base/"scores.tsv",table)
    ti.write(base/"verified.json",dict(files={"scores.tsv":ti.digest(base/"scores.tsv")}))
    ti.table(tmp_path/"R0181_scores.tsv",[dict(r,run="R0181") for r in table])
    row, = ti.comparisons("ob","phy",1,{"OrthoBench"})
    assert float(row["f1"])==.75


def test_split_propagation():
    g = np.array([0,1,2,0,3])
    parent = np.array([0,0,1,2,3])
    ok = ti.at_source(g,parent)
    np.testing.assert_array_equal(ok,[0,0,1,1])
    sp = np.arange(5)
    mask = ti.composition(g,sp)[3]
    # 3 shares a source with a split copy and must abstain as well.
    raw = dict(x=np.array([3,2]),y=np.array([2,4]),score=np.ones(2),gap=np.ones(2),
               copy=np.ones(2),reciprocal=np.ones(2,bool))
    data = ti.project(raw,g,parent,parent,mask)
    np.testing.assert_array_equal(data["x"],[2])
    np.testing.assert_array_equal(data["pair"],[11])


def test_preserves_disjointness():
    g = np.array([0,0,1,2])
    sp = np.array([0,1,0,2])
    mask = ti.composition(g,sp)[3]
    raw = dict(x=np.array([1,2]),y=np.array([2,3]),score=np.ones(2),gap=np.ones(2),
               copy=np.ones(2),reciprocal=np.ones(2,bool))
    data = ti.project(raw,g,np.arange(4),np.arange(4),mask)
    np.testing.assert_array_equal(data["pair"],[5])
