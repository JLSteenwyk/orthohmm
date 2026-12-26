from collections import Counter
from order_controls import ARMS,MODES,sequence


def test_balanced_case_order_across_seeds():
    expected = {(m,a) for a in ARMS for m in MODES}
    for j in range(4):
        stages = [sequence(i,j) for i in range(8)]
        assert all(set(v)==expected and len(v)==4 for v in stages)
        for column in zip(*stages):
            assert Counter(column)==Counter({k:2 for k in expected})
