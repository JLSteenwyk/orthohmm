import numpy as np
import pytest

from common import PHY,WORKING,write
from fresh_verify import checked_projection
from simulation_errors import events,origin
from ygob_confirmation import change,projected


def test_history_compares_ancestral_copies_before_classifying_orthologs():
    graph={"Root_1":("D",("Root_2","Root_3")),
           "Root_2":("S",("a_1","b_1")),"Root_3":("S",("a_2","b_2")),
           "a_1":("F",()),"b_1":("F",()),"a_2":("F",()),"b_2":("L",())}
    calls=events(graph,{"a_1","a_2","b_1"},{"a","b"})
    assert calls=={("a_1","b_1"):"earlier_duplication",("a_2","b_1"):"stem_paralog"}
    with pytest.raises(ValueError,match="Observed"):
        events(graph,{"b_2"},{"a","b"})


def test_history_marks_descendant_duplicates_and_respects_missing_taxa():
    graph={"Root_1":("S",("ab_1","c_1")),"ab_1":("D",("ab_2","ab_3")),
           "ab_2":("S",("a_1","b_1")),"ab_3":("S",("a_2","b_2")),
           "b_2":("D",("b_3","b_4"))}
    leaves={"c_1","a_1","a_2","b_1","b_3","b_4"}
    graph.update({v:("F",()) for v in leaves})
    cases=events(graph,leaves-{"b_4"},{"a","b","c"})
    assert cases["b_3","c_1"]=="later_internal_copy"
    assert cases["a_1","b_1"]=="earlier_duplication"
    assert cases["a_2","b_3"]=="later_terminal_copy"
    assert cases["a_2","b_1"]=="internal_paralog"
    assert not any("b_4" in p for p in cases)


def test_provenance_is_not_transitive_to_an_intra_source_prediction():
    src={"x":("R","1","hmm_island"),"y":("R","1","hmm_island"),"z":("R","2","hmm_island")}
    assert origin("added","phy","x","z",src)=="hmm_island"
    assert origin("added","phy","x","y",src)=="root_choice"
    assert origin("removed","phy","x","y",src)=="root_choice"
    assert origin("removed","seq","x","y",src)=="core_split"


def test_recovery_evidence_cannot_hide_missing_cross_calls(tmp_path):
    tree=tmp_path/PHY
    tree.mkdir()
    (tmp_path/WORKING).mkdir()
    (tmp_path/WORKING/"phylogeny_candidate_superfamilies.txt").write_text("a b\nc\nd\n")
    (tree/"orthohmm_root_hogs.tsv").write_text("root_hog\tsource_family\tgenes\n1\tR\ta,b,c\n2\tFamily2\td\n")
    (tree/"orthohmm_recovery.tsv").write_text(
        "recovery_family\tevidence\tsource_family\tgenes\nR\thmm_complement\tFamily0\ta,b\nR\thmm_complement\tFamily1\tc\n")
    write(tree/"provenance_manifest.json",dict(family_recovery=dict(cross_family_confidence="medium",
          cross_family_pairs=2,source_families=2,families=1,evidence={"hmm_complement":1},root_choices={})))
    args=tmp_path,{v:i for i,v in enumerate("abcd")},np.arange(4),np.array([0,0,0,1])
    assert checked_projection(*args,np.array([1,2,6]))["cross_family_pairs"]==2
    with pytest.raises(ValueError,match="Incomplete"):
        checked_projection(*args,np.array([1,6]))
    with pytest.raises(ValueError,match="outside"):
        checked_projection(*args,np.array([2,3,6]))


def test_pillar_projection_does_not_infer_negatives_from_unlabeled_proteins():
    truth={("a","b"),("c","d")}
    before=projected({"X":["d","c","e"],"Y":["a","b"]},set("abcd"))
    after=projected({"X":["b","a","c","e"],"Y":["d"]},set("abcd"))
    assert change(truth,before,after)==dict(retained_tp=1,retained_fp=0,added_tp=0,
            added_fp=2,lost_tp=1,removed_fp=0,marginal_precision=0.)
