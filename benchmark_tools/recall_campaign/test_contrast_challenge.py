import numpy as np
from contrast_challenge import edits,incomplete,panel


def test_balanced_fragments_and_deterministic_draws():
    labels = [f"g{i}" for i in range(2000)]
    changed = edits(labels,300,18)
    assert edits(labels[::-1],300,18)==changed
    ends = [b-a for a,b in changed.values() if a==0 or b==300]
    internal = [b-a for a,b in changed.values() if a>0 and b<300]
    assert 150<len(ends)<250 and all(30<=v<=90 for v in ends)
    assert 150<len(internal)<250 and all(15<=v<=45 for v in internal)
    t = panel.Branch("S",0.,tuple(panel.Branch(x,.4) for x in ["s1","s2","s3"]))
    before = np.random.get_state()
    a = incomplete(t,160,.35,19)
    b = incomplete(t,160,.85,19)
    assert a==incomplete(t,160,.35,19)
    assert a!=b and {k:len(v) for k,v in a.items()}=={k:len(v) for k,v in b.items()}
    assert np.array_equal(before[1],np.random.get_state()[1])
