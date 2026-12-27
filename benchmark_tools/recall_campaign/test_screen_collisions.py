import screen_collisions as sc


def test_ambiguity_only_when_decisions_change_within_a_tie():
    data = [("a", True), ("a", True), ("b", False), ("c", True), ("c", False), ("c", False)]
    expected = dict(visible_vectors=3, always_pass=1, always_fail=1, mixed=1,
                    mixed_passing_profiles=1, mixed_failing_profiles=2,
                    full_vectors=6, fail=3, pass_all=3)
    assert sc.collapse(data) == sc.collapse(reversed(data)) == expected


def test_equal_means_need_not_be_visible_ties():
    assert sc.collapse([((.5, 1.), False), ((1., .5), True)])["mixed"] == 0
