from io import StringIO

import dendropy
import pytest

from marker_topology import pruned,rooted_taxa,topology


def test_marker_topology_compares_correct_subset(tmp_path):
    raw = tmp_path/"larger.nwk"
    tree = dendropy.Tree.get(file=StringIO("((a,b),(c,(d,e)));"),schema="newick")
    tree.write(path=str(raw),schema="newick")
    taxa = list("abcd")
    cut = pruned(raw,taxa,tmp_path/"pruned.nwk")
    assert rooted_taxa(cut)==set(taxa)
    exact = topology(cut,cut)
    assert exact["topology_gate"] and exact["rf"]==0 and exact["true_splits"]==1
    assert rooted_taxa(raw)==set("abcde")
    with pytest.raises(ValueError,match="taxa not"):
        pruned(raw,list("abcf"),cut)
