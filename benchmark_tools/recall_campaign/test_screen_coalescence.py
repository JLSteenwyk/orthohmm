import numpy as np
import pytest
import screen_coalescence as sc


def test_promotions():
    def score(name,v,p,canonical=True):
        return dict(advance=str(canonical),experiment=name,mean_F1=v,primary_mean_F1=p)
    controls = [score("full.all",1.,1.),score("drop.single",.99,.98),
                score("full.local.taxon.mutual.any",.98,.98,False)]
    assert sc.choose(controls) is None
    arms = [score("both.local.path.mutual.any",.90,.91),
            score("drop.source.path.mutual.any",.90,.90)]
    assert sc.choose(controls+arms)==arms[0]["experiment"]
    assert sc.choose(arms[::-1])==arms[0]["experiment"]


def test_registered_projections(monkeypatch):
    owner = np.array([0,0,2],np.int32)
    def cache(d,source,key):
        if source=="R576":
            return {name+".only":owner for name in sc.cc.METHODS}
        return dict(owner=owner,roots=np.array([0]),passed=np.eye(1,18,dtype=bool))
    monkeypatch.setattr(sc.ti,"cache",cache)
    out = list(sc.project(None,"seq"))
    assert len(out)==54 and len({(k,s) for k,s,*_ in out})==54
    assert np.array_equal(out[0][2],owner)
    assert np.array_equal(out[-1][2],np.arange(3))
    owner[:]=np.arange(3)
    with pytest.raises(ValueError):
        list(sc.project(None,"phy"))
