import dendropy
import numpy as np
import pytest

import tie_worker as check
import tie_runs
from orthohmm import family_recovery as rec, phylogeny as phy


def test_original_slots_masks_and_tie():
    names = list("abcdefghi")
    rename = dict(zip(names,"ZYXWVUTSR"))
    lengths = np.array([21,22,22,22,22,21,25,28,32])
    g = np.array([0]*5+[1]*4)
    sp = np.array([0,1,2,2,1,1,3,3,1])
    old,new,masks,replaced = check.opposite(g,sp,lengths,names,rename,rec.representatives)
    assert masks.shape==(6,1)
    assert replaced==[["b","e",0]]
    assert list(new)==[4,2,3,7,6,8]
    assert list(old)==[1,2,3,7,6,8]
    with pytest.raises(ValueError):
        check.opposite(g,sp,lengths,names[::-1],rename,rec.representatives)


def test_change_only_the_last_root_key():
    # All possible roots have three duplications and zero losses.
    tree = dendropy.Tree.get(data="((a,b),(c,d));",schema="newick")
    guide = dendropy.Tree.get(data="[&R] (X,Y);",schema="newick")
    species = {k:"X" for k in "abcd"}
    root = phy.root_gene_tree_min_duplication_loss
    before = root(tree.clone(depth=2),guide,species)
    alternate = check.alternate_root(root,tree,guide,species,dict(zip("abcd","zyxw")),{})
    assert check.split(before)!=check.split(alternate)
    assert {leaf.taxon.label for leaf in alternate.leaf_node_iter()}==set("abcd")
    with pytest.raises(ValueError):
        check.alternate_root(root,tree,guide,dict(species,z="X"),{},{})


def test_experimental_scope():
    ids = {"a":"x","b":"y"}
    for mode,arm,options in tie_runs.CELLS:
        for code in options:
            a,b = [tie_runs.plan(ids,k,mode,arm,code)["rename"] for k in tie_runs.KINDS]
            assert all(b[a[x]]==x for x in ids)
    with pytest.raises(ValueError):
        tie_runs.plan(ids,"genes","seq","recovery","T")
    with pytest.raises(ValueError):
        tie_runs.plan({"a":"a"},"matched","phy","control","sham")
