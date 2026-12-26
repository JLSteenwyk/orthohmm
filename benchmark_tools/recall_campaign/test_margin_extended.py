import numpy as np
import pytest

import margin_extended as me


def test_bytecheck():
    old = dict(keys=np.array([23]),weight=np.array([.74]),active=np.array([True]))
    new = dict(old,keys=np.array([12,23]),weight=np.array([.9,.74]))
    me.preserves(old,new)
    with pytest.raises(ValueError):
        me.preserves(old,dict(new,weight=np.array([.9,np.nextafter(.74,1.)])))
    with pytest.raises(ValueError):
        me.preserves(old,dict(new,weight=new["weight"].astype(np.float32)))
    with pytest.raises(ValueError):
        me.preserves(old,dict(new,keys=np.array([12,20])))


def test_confirm():
    r = dict(domain="core",endpoint="OB",threshold=.9,added=1,added_fp=1,
             available=0,corroborated=42,max_f1=.72)
    result = me.confirm([dict(r,added=12,available=3)],[r])
    assert result[0]["further_added"]==11
    with pytest.raises(ValueError):
        me.confirm([dict(r,added_fp=0)],[r])
    with pytest.raises(ValueError):
        me.confirm([r],[r,r])
