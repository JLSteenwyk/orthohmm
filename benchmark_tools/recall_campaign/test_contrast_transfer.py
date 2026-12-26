import numpy as np

from contrast_transfer import short_external,short_internal,site_mask,project,decision,POLICY


def test_no_contrast_for_untested_rival_and_ties():
    rows = np.array([[0,0,0,50,0,0],[1,1,55,55,0,1],[2,2,60,60,0,2],
                     [1,0,0,45,0,0],[3,1,12,62,2,2]])
    assert site_mask(rows).tolist()==[True,False,True,False,False]
    true = np.ones(5,bool)
    z = dict(valid=true,strict=true,votes=np.full(5,3,int),rbh=true,direct=true,local=np.ones(5),
             align=np.tile([1.,.5,0.,0.],(5,1)),contradicted=~true,weak70=np.full(5,7),
             weak90=np.full(5,7),site=rows)
    z["weak70"][2] = 1
    z["votes"][0] = 2
    for label,short,rules in (("internal",short_internal,decision.study.internal_rules),
                             ("external",short_external,decision.study.external_rules)):
        observed = short(z)&site_mask(rows)
        assert np.array_equal(observed,dict(rules(z))[POLICY[label]])


def test_restricting_to_eligible_calls_preserves_source_order():
    g,sp = np.arange(6),np.array([0,1,0,1,0,1])
    keys = np.array([1,3,5,8,10,15,17,22,29])
    z = dict(keys=keys,rbh=keys%3==0,inside=keys%2==0,strict=keys!=3,local=np.ones(len(keys)))
    mask = z["strict"]
    new,added,count = project(z,g,sp,mask)
    assert count==5 and len(np.unique(new))==1 and np.array_equal(added,keys[mask])
