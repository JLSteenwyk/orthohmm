import pytest

from copy_account import matrix, total, transitions, verify


def data():
    return [dict(label=label, partition=p, native=a, n=n)
            for label, p, a, n in (("positive", 0, 0, 2), ("positive", 3, 3, 4),
                                   ("positive", 2, 4, 6), ("positive", 2, 6, 8),
                                   ("negative", 1, 1, 3), ("negative", 4, 0, 1))]


def test_eligibility_is_not_a_call_and_arms_can_lose_pairs():
    m = matrix(data(), True)
    r = {(v["label"], v["eligibility"]): v for v in transitions(m, 2)}
    new = r["positive", "new"]
    assert (new["n"], new["recovered"], new["of_not_recovery"], new["uncalled"]) == (14, 8, 6, 6)
    assert r["negative", "lost"]["lost"] == 3
    assert total(m, "positive", no=7) == 2
    native = [dict(tp=4, fp=3, fn=16), dict(tp=12, fp=0, fn=8), dict(tp=14, fp=0, fn=6)]
    ref = dict(references=20, supported=4, fp=3)
    verify(m, ref, native)
    with pytest.raises(ValueError, match="partition"):
        verify(m, dict(ref, fp=2), native)
    with pytest.raises(ValueError, match="native"):
        verify(m, ref, [dict(native[0], fn=15)])


def test_invalid_cells_are_not_silently_aggregated():
    rows = data()
    for extra in (rows[0], dict(rows[0], label="negative"), dict(rows[2], n=-1, partition=1)):
        with pytest.raises(ValueError, match="cell"):
            matrix(rows + [extra], True)
    with pytest.raises(ValueError):
        matrix(rows, False)
    with pytest.raises(ValueError, match="ablation"):
        list(transitions(matrix(rows, True), 3))
