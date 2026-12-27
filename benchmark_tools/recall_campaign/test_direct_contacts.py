import numpy as np
import pytest
from direct_contacts import directed,incidence
from reference import Reference


def test_phy_product_origin():
    from direct_contacts import bind
    from validation_register import records
    for ref in records("R492_audit",mode="phy",arm="recovery"):
        name = ref["endpoint"]
        observed, = records("R668_scores",endpoint=name,arm="recovery",configuration="OrthoHMM2-Phy")
        files = {k:ref[k] for k in ("pairs","membership")}
        assert bind(name,files)==observed["source"]
        for k in files:
            with pytest.raises(ValueError):
                bind(name,dict(files,**{k:"changed"}))


def test_scores_against_unwatched_competitors():
    q,t,w = np.array([0,0,1,1,2]),np.array([1,2,0,1,1]),np.array([2.,5.,1.,7.,2.])
    sp = np.array([0,1,1])
    watch = np.array([1,1,0],bool)
    keys,values = directed(3,sp,[(q[:2],t[:2],w[:2]),(q[2:],t[2:],w[2:])],watch,False)
    assert keys.tolist()==[1]
    assert values["relative_both"].tolist()==[.4]
    assert values["relative_any"].tolist()==[1.]
    assert values["absolute_both"].tolist()==[1.]
    keys,values = directed(3,sp,[(q,t,w)],watch,True)
    assert keys.tolist()==[1,2,5]
    assert values["absolute_both"].tolist()==[1.,0.,0.]
    assert values["relative_both"].tolist()==[.4,0.,0.]
    with pytest.raises(ValueError):
        directed(3,sp,[(q,t,w)]*2,watch,False)


def test_ob_count_both_sides_without_uncertain():
    ref = Reference("OrthoBench",[(0,0,1,True,False),(1,2,3,True,False)],np.arange(5))
    ref.groups = {0:{0,1},1:{2,3}}
    ref.excluded = {0:{4},1:set()}
    unit,pos,truth = incidence(ref,np.array([1,2,4]))
    assert list(zip(unit,pos,truth,strict=True))==[(0,0,1),(0,1,0),(1,1,0)]


def test_reference_errors_cross_species_only():
    ref = Reference("TreeFam-A",[(0,0,1,1,0),(0,0,2,0,0),(0,1,2,0,0)],np.array([0,1,1]))
    unit,pos,truth = incidence(ref,np.array([1,2,5]))
    assert pos.tolist()==[0,1]
    assert truth.tolist()==[True,False]


def test_no_vgnc_one_sided_negatives():
    ref = Reference("VGNC",[(0,0,1,1,0)],np.array([0,1,1,0,0]))
    ref.vgnc = {0:"A",1:"A",2:"B",3:"B",4:"C"}
    ref.species_labels = {0:set("ABC"),1:set("AB")}
    unit,pos,truth = incidence(ref,np.array([1,2,8,9]))
    assert pos.tolist()==[0,1,2]
    assert truth.tolist()==[True,False,False]


def test_three_both_selected():
    ref = Reference("Three Kingdoms",[(0,0,1,1,0)],np.array([0,1,1,2]))
    ref.owner = {0:0,1:0,2:1}
    unit,pos,truth = incidence(ref,np.array([1,2,3,6,7]))
    assert pos.tolist()==[0,1,3]
    assert truth.tolist()==[True,False,False]


def test_receipt_links_evidence_separately(tmp_path,monkeypatch):
    import direct_contacts as mod
    from common import read
    from types import SimpleNamespace as NS

    (tmp_path/"results").mkdir()
    monkeypatch.setenv("SLURM_JOB_ID","11")
    monkeypatch.setattr(mod,"REC",tmp_path)
    monkeypatch.setattr(mod,"shutil",NS(disk_usage=lambda d:NS(free=300*2**30)))
    monkeypatch.setattr(mod,"task_cpus",lambda:1)
    monkeypatch.setattr(mod,"inputs",lambda ds:(NS(refs=[NS(name="ep",qfo=True)]),[],dict(membership=[],closure=[]),{}))
    monkeypatch.setattr(mod,"Outcome",lambda *a,**k:None)
    monkeypatch.setattr(mod,"search",lambda d:([],[],dict(source="input")))
    monkeypatch.setattr(mod,"bind",lambda *a:"link")
    seen = []
    monkeypatch.setattr(mod,"checked",lambda *a:seen.append(a[3]))
    monkeypatch.setattr(mod,"measured",lambda *a:([dict(test=1)],dict(unit=[])))
    mod.run("R842-ob")
    assert read(tmp_path/"results/R842-ob/verified.json")["hits"]==dict(source="input")
    assert seen==["link"]
