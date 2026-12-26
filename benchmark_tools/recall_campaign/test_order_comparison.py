import numpy as np
import pytest

import order_comparison as c


def test_repetition_identical():
    def item(keys,v):
        return ["a","b","c"],np.array(keys),np.array(v)
    base=item([2,3],[1,2])
    more=item([1,2,3],[1,1,2])
    assert c.check_hits(base,more,True)["new_hits"]==1
    with pytest.raises(ValueError):
        c.check_hits(more,base,False)
    changed=item([2,3],[2,2])
    with pytest.raises(ValueError):
        c.check_hits(base,changed,True)
    assert c.check_hits(base,changed,False)["changed_hits"]==1
    with pytest.raises(ValueError):
        c.check_hits(changed,base,False)


def test_locus():
    initial={("a","b"),("c","d")}
    new={("a","b"),("a","c"),("b","d")}
    vals=c.movement(initial,new,{("a","b"),("c","d")},{"a","c"},{"a":1,"b":1,"c":1,"d":2})
    assert {(x["change"],x["kind"],x["affected"]) for x in vals}=={
         ("gain","paralog",2),("loss","tp",1),("gain","between",0)}


def test_fixed_seed_bootstrap():
    data=[dict(seed=i,mode=m,context=ctx,arm=a,against=b,d_precision=i/10)
          for i in range(8) for m in ("seq","phy") for ctx in ("plain","moved")
          for a in c.SCRIPTS for b in ("wide","control") if a!=b]
    out=c.summary(data)
    assert len(out)==20 and out==c.summary(data[::-1])
    assert all(r["lo"]<.35<r["hi"] and r["n"]==8 for r in out)
    with pytest.raises(ValueError):
        c.summary(data+data[:1])
