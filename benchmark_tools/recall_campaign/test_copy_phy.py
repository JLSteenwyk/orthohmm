from types import SimpleNamespace

import pytest

from copy_phy import keys, prepare


def test_keys_preserve_first_pool_and_flag_new_full_families():
    pp = SimpleNamespace(family_requires_reconciliation=lambda g,sp: len(g)>1,
                         _family_tree_input_hash=lambda fid,g,s,c: fid+"input")
    def saved(genes,name):
        return SimpleNamespace(genes=genes, family_id=name, tree_input_sha256=name+"input",
                               raw_tree_sha256=name+"tree")
    a,b,c = [(i,i+1) for i in (2,4,6)]
    audit, fresh, reused, pending = keys([(1,),c,a,b],None,None,None,pp,
                                         {a:saved(a,"A")}, {a:saved(a,"alt"), b:saved(b,"B")})
    assert audit == [(2,"A","Ainput","Atree")]
    assert fresh == [c,b] and pending == [c]
    assert reused == [*audit,(3,"B","Binput","Btree")]
    with pytest.raises(ValueError,match="inputs"):
        keys([a],None,None,None,pp,{a:saved(b,"B")},{})
    with pytest.raises(ValueError,match="sources"):
        prepare(None,None,None,{"policy":"neither"},[])
