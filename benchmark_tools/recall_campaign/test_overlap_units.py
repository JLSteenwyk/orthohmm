from itertools import product

import pytest

import direct_groups
import journal_groups
import overlap_units as u
import overlap_check as c
import raw_score


REFS = [({"A","B","C"},{"U"}),({"D","E"},set())]
SIZES = {1:(3,1),2:(2,0)}
GROUPS = [["A","B","D","U"],["C"]]


def example(extra=False):
    groups = [[*GROUPS[0],"Z"],["C"]] if extra else GROUPS
    return journal_groups.intersections(REFS,groups,{"Z"})[1]


def test_pairs_versus_genes():
    cells = example()
    pair,_ = direct_groups.evaluate("ob",REFS,map(set,GROUPS))
    results = raw_score.summary("OrthoBench",pair)
    assert pair==[(1,2,2,0.5),(0,3,1,1)]
    score = u.calculate(cells,SIZES,True,True,True)
    assert score["counts_sha"]==raw_score.sufficient(pair)
    for k in u.PAIR:
        assert score[k]==pytest.approx(results[k[5:]])
    assert score["fusion"]==1 and score["fission"]==0.5
    assert score["missing_groups"]==0 and score["missing_genes"]==.2
    assert score["precision"]==pytest.approx((2*2/3+1+2*1/4)/5)
    assert score["recall"]==pytest.approx((5/3+1)/5)
    omitted = u.calculate(cells,SIZES,True,True,False)
    assert omitted["counts_sha"]==score["counts_sha"]
    assert omitted["recall"]==pytest.approx(3/5)
    assert omitted["missing_genes"]==.4 and omitted["fission"]==0
    assert omitted["self_credit"]+omitted["assignment_credit"]==pytest.approx(
        omitted["recall"]-omitted["pair_recall"])


@pytest.mark.parametrize("mask,all_species,singletons",product([True,False],repeat=3))
def test_independent_implementation(mask,all_species,singletons):
    cells = example(True)
    a = u.calculate(cells,SIZES,mask,all_species,singletons)
    b = c.rates(cells,{1:3,2:2},not singletons,not all_species,mask)
    assert set(b)==set(c.EFFECTS)
    for k in b:
        assert a[k]==pytest.approx(b[k])
    if not all_species:
        assert a==u.calculate(example(),SIZES,mask,True,singletons)
    assert all(0<=a[k]<=1 for k in b)


def test_all_unassigned_after_omission():
    cell = [example()[2]]
    a = u.calculate(cell,SIZES,True,True,False)
    assert a["missing_groups"]==a["missing_genes"]==1
    assert all(a[k]==0 for k in u.PAIR+u.GAP+u.METRICS[2:])


@pytest.mark.parametrize("mutate",[
    lambda d: [], lambda d:d*2,
    lambda d:[dict(d[0],n=4)],lambda d:[dict(d[0],hit=0)],
    lambda d:[dict(d[0],masked=2)],lambda d:[dict(d[0],extra=-1)],
    lambda d:[dict(d[0],extra=2)],lambda d:[dict(d[0],size=5),d[1]],
    lambda d:[dict(d[0],masked=0,size=2),dict(d[1],size=2)],
    lambda d:d+[dict(d[2],group=3)],
    lambda d:[d[0],dict(d[0],hit=1,group=4)],
])
def test_bad_partition(mutate):
    with pytest.raises(ValueError):
        u.calculate(mutate(example()),SIZES,True,True,False)


def test_bad_digest():
    with pytest.raises(ValueError,match="R827"):
        u.assessments([({"source":"local"},SIZES,example(),{"counts_sha":"changed"})])


def test_cannot_silently_omit_a_paper_row(monkeypatch):
    c.boundaries()
    read = c.records
    monkeypatch.setattr(c,"records",lambda table,**kw: [
        r for r in read(table,**kw) if table!="R1037_joins" or r["first"]!="10"])
    with pytest.raises(KeyError):
        c.boundaries()


def test_existing_both_conventions(monkeypatch):
    entries = c.records("R1034_scores")
    c.verify(entries)
    with pytest.raises(ValueError,match="Repeated"):
        c.verify(entries+entries[:1])
    data = [dict(row) for row in entries]
    data[0]["pair_precision"]="0"
    with pytest.raises(ValueError,match="omit_minus_retain"):
        c.verify(data)
    data[0]=dict(entries[0],precision="0")
    with pytest.raises(ValueError,match="omit_minus_retain"):
        c.verify(data)
    original = c.records

    def changed(table,**kw):
        rows = original(table,**kw)
        if table=="R1034_article":
            rows[0]["difference"]="1.0"
        return rows

    monkeypatch.setattr(c,"records",changed)
    with pytest.raises(ValueError,match="difference"):
        c.run()


def test_intersection_robustness(monkeypatch):
    original = u.records

    def changed(table,**kw):
        rows = original(table,**kw)
        if table=="R1033_panels":
            rows[0]["assigned"]="0"
        return rows

    monkeypatch.setattr(u,"records",changed)
    with pytest.raises(ValueError,match="membership input"):
        u.scope()
