import numpy as np

from slot_screen import rules


def test_filters_do_not_reallocate_losing_slots():
    g = np.array([0,0,1,2,3])
    z = dict(keys=np.array([1,13,19]),margin=np.array([[.2,.1],[.02,.31],[0.,.3]]),
             fraction=np.array([1.,.8,.85]),reciprocal=np.array([.01,0.,.05]),
             tracks=np.array([[[1,0,0]],[[1,1,0]],[[0,0,0]]]))
    menu = {k:(list(offers),m) for k,offers,m in rules(g,z)}
    assert len(menu)==192
    assert menu["geometric_0.0_any_neutral_all"]==([1,13],1)
    assert menu["geometric_0.0_any_outgroup_all"]==([1],0)
    assert menu["relative_0.3_close_neutral_free"]==([19],1)
    assert menu["relative_0.05_distinct_neutral_inside"]==([],0)
