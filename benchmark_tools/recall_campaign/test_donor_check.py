from itertools import combinations,permutations
from types import SimpleNamespace

import numpy as np
import pytest

import donor_check as audit
import donor_pruning as op
from test_donor_pruning import direct, products, topology


def test_sorted_group_equivalence_and_verification():
    guide = topology()
    for p in permutations(range(5)):
        a,b,sp = products(np.array(p))
        saved,_,_ = op.fixed(a,b,sp,guide)
        assert audit.verify_seeds(a,b,sp,saved)=={"raw":5,"slots":4,"unique":2}
        for rule,keys in saved.items():
            prior = op.combine(a,keys,sp)
            restored = np.unique(audit.union(a.groups,keys),return_inverse=True)[1].reshape(-1)
            assert np.array_equal(restored,prior.groups)
            if rule not in ("raw","slots"):
                check = audit.topology(sp,prior.pairs,keys,guide,rule!="path_only")
                assert check["checked"]==len(keys)
        with pytest.raises(ValueError):
            audit.verify_seeds(a,b,sp,dict(saved,slots=saved["raw"]))


def test_independent_path_and_triples():
    sp = np.arange(5)
    allpairs = list(combinations(range(5),2))
    guide = topology()
    seen = set()
    for i in range(1,1<<len(allpairs)):
        edges = [e for j,e in enumerate(allpairs) if 1<<j&i]
        calls = np.array([a*5+b for a,b in edges],np.int64)
        expected = direct(5,edges,sp,guide)
        if any(x&1 for x in expected.values()):
            with pytest.raises(ValueError,match="orthology graph"):
                audit.topology(sp,calls,calls,guide,False)
            seen.add("path")
        elif any(x&2 for x in expected.values()):
            with pytest.raises(ValueError,match="triple"):
                audit.topology(sp,calls,calls,guide,True)
            seen.add("triple")
        else:
            stats = audit.topology(sp,calls,calls,guide,True)
            assert stats["checked"]==len(calls)
            seen.add("valid")
    assert seen=={"valid","path","triple"}


def test_pruning_domain_counts_repeated_keys_once_per_label():
    ref = SimpleNamespace(name="SwissTrees",eligible=np.array([True,True,False,True]),
       keys=np.array([3,3,4,5]),positive=np.array([True,True,True,False]),
       families=("r","s"),fi=np.array([0,1,0,0]))
    assert audit.incidence(ref,np.array([3,4,5]))==([(1,1,1),(1,0,0)],2)


def test_vgnc_negatives_need_both_labels_in_both_taxa():
    ref = SimpleNamespace(name="VGNC",eligible=np.ones(2,bool),keys=np.array([2,8]),
        sp=np.array([0,0,1,1,2]),n=5,vgnc=dict(enumerate("ababa")),
        species_labels={0:set("ab"),1:set("ab"),2:{"a"}})
    assert audit.incidence(ref,np.array([2,3,9]))==([(1,1,1)],2)
