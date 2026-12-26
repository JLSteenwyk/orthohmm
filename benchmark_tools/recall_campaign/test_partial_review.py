import pytest
from partial_review import topology


def test_rooted_differs_while_unrooted_matches(tmp_path):
    ref = tmp_path/"ref.nwk"
    inp = tmp_path/"test.nwk"
    ref.write_text("((A,B),(C,(D,E)));")
    inp.write_text("((D,E),(C,(A,B)));")
    result = topology(ref,inp)
    assert result["shared_splits"]==2 and result["clade_recall"]<1 and result["topology_gate"]
    inp.write_text("((B,D),(C,(A,E)));")
    assert not topology(ref,inp)["topology_gate"]
    inp.write_text("((A,B),(D,E));")
    with pytest.raises(ValueError):
        topology(ref,inp)
