import pytest

import expansion_summary as view


def test_cell_specific_product():
    r = dict(unit="native",source_sha="trees",proteins=20,precision=.9,recall=.9,f1=.9)
    check = lambda ds,label: view.verify_stage(r,{label:"trees"},ds,"VGNC",label,20)
    check("qfo",view.A)
    check("qfo",view.C)
    for ds,cell in (("qfo",view.JOIN),("ob",view.A),("qfo",view.RS)):
        with pytest.raises(ValueError):
            check(ds,cell)


def test_cross_effect_follows_two_orders():
    example = dict(change=7,family_first=2,family_last=6,guide_first=1,guide_last=5,
                   family=4,guide=3,interaction=4)
    view.split(example,3,4,5,10)
    for key in example:
        with pytest.raises(ValueError):
            view.split(dict(example,**{key:0}),3,4,5,10)


def test_paired_or_pooled():
    before = dict(tp=6,fp=2,fn=4,precision=.75,recall=.6,f1=2/3)
    after = dict(tp=8,fp=2,fn=2,precision=.8,recall=.8,f1=.8)
    r = dict(retained_tp=5,lost_tp=1,added_tp=3,retained_fp=2,removed_fp=0,added_fp=0)
    for name in view.M:
        r.update({name+"_lo":"NA",name+"_hi":"NA","delta_"+name:after[name]-before[name]})
    view.delta(r,before,after,False)
    with pytest.raises(ValueError):
        view.delta(r,before,after,True)
    for k in view.M:
        r.update({k+"_lo":"-0.05",k+"_hi":"0.21"})
    view.delta(r,before,after,True)
    with pytest.raises(ValueError):
        view.delta(r,before,after,False)
    for changes in (dict(removed_fp=1),dict(delta_f1=.1),dict(recall_lo=1)):
        with pytest.raises(ValueError):
            view.delta(dict(r,**changes),before,after,True)


@pytest.mark.parametrize("name,key",[
    ("R747a_pairs","species"), ("R747b_pairs","packed"), ("R747b_pairs","native"),
    ("R747_native","retained"), ("R747_native","outside_roots"),
    ("R747_native","cells"), ("R747_native","assessment"), ("R747_native","recall")])
def test_reject_drift_in_official_pairs_or_assessment(monkeypatch,name,key):
    read = view.records
    view.official()

    def changed(table,**filters):
        values = read(table,**filters)
        if name==table:
            values[0] = dict(values[0],**{key:"0"})
        return values

    monkeypatch.setattr(view,"records",changed)
    with pytest.raises(ValueError):
        view.official()
