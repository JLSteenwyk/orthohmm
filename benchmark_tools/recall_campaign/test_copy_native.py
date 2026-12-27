import pytest

from copy_native import flags, settings, schedule


def test_inference_contrast_is_one_fixed_change():
    assert flags("observed") == {}
    assert flags("no_large") == {"copy_split_min_size": 0}
    with pytest.raises(ValueError):
        flags("neither")
    cases = [(i, *r) for i in range(8) for r in schedule(i)]
    assert len(set(cases)) == len(cases) == 68
    assert {a[:2] for a in cases if a[2] == "observed"} == {(0, 50)}
    assert {a[1] for a in cases} == {50, 51}
    with pytest.raises(ValueError):
        list(schedule(8))


def test_preserve_flag_associations_not_flat_cli_tokens():
    a = settings(["--family_recovery", "--x", "0", "--y", "1"])
    assert a == settings(["--y", "1", "--x", "0", "--family_recovery"])
    assert a != settings(["--family_recovery", "--x", "1", "--y", "0"])
    for invalid in (["--x"], ["--x", "a", "--x", "b"], ["x", "0"]):
        with pytest.raises(ValueError):
            settings(invalid)
