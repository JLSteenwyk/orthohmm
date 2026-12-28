import pytest

import audit_space as a


@pytest.fixture
def layout(monkeypatch, tmp_path):
    primary, secondary = tmp_path/"primary", tmp_path/"secondary"
    for d in [primary, secondary]:
        d.mkdir()
        (d/"tmp").mkdir()
        (d/"cache").mkdir()
    (primary/"results").mkdir()
    monkeypatch.setattr(a, "REC", primary)
    monkeypatch.setenv("OH_AUDIT_STORE", str(secondary))
    monkeypatch.setenv("TMPDIR", str(secondary/"tmp"))
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(secondary/"cache"))
    caps = {primary: (1, 190*a.GIB), secondary: (2, 200*a.GIB)}
    monkeypatch.setattr(a, "volume", lambda d: caps[primary if d==primary else secondary])
    return primary, secondary, caps


def test_secondary_untimed(layout):
    root, second, _ = layout
    path, scratch, info = a.reserve("R100-all")
    checkout = root/"results"/"R100-all"
    assert checkout.is_symlink() and checkout.resolve() == path == second/"R100-all"
    assert scratch == second/"tmp"
    assert info["output_free"] == 200*a.GIB and info["primary_free"] == 190*a.GIB
    assert info["separate"] and info["policy"] == a.digest(a.__file__)
    (path/"verified.json").write_text("check")
    assert list((root/"results").glob("R*/verified.json")) == [checkout/"verified.json"]
    with pytest.raises(FileExistsError):
        a.reserve("R100-all")
    assert (checkout/"verified.json").read_text() == "check"


def test_original_floor(layout, monkeypatch):
    root, _, caps = layout
    monkeypatch.delenv("OH_AUDIT_STORE")
    caps[root] = (1, 200*a.GIB-1)
    with pytest.raises(ValueError, match="Insufficient"):
        a.reserve("R100-all")
    caps[root] = (1, 200*a.GIB)
    dest, tmp, info = a.reserve("R100-all")
    assert not info["separate"] and not dest.is_symlink()
    assert dest == root/"results"/"R100-all" and tmp == root/"tmp"


@pytest.mark.parametrize("bad", ["primary", "secondary", "same", "tmp", "cache", "input", "alias"])
def test_rejected_storage(layout, bad, monkeypatch):
    first, second, caps = layout
    if bad == "primary":
        caps[first] = (1, 190*a.GIB-1)
    if bad == "secondary":
        caps[second] = (2, 200*a.GIB-1)
    if bad == "same":
        caps[second] = (1, 300*a.GIB)
    if bad == "tmp":
        monkeypatch.setenv("TMPDIR", str(first/"tmp"))
    if bad == "cache":
        monkeypatch.setenv("NUMBA_CACHE_DIR", str(first/"cache"))
    if bad == "alias":
        (first/"alias").symlink_to(second, target_is_directory=True)
        monkeypatch.setenv("OH_AUDIT_STORE", str(first/"alias"))
    with pytest.raises(ValueError):
        a.reserve("R100-ob" if bad == "input" else "R100-all")
    assert not list((first/"results").iterdir())
    assert not (second/"R100-all").exists()


def test_refuse_occupied_scratch(layout):
    first, second, _ = layout
    taken = second/"R100-all"
    taken.mkdir()
    with pytest.raises(FileExistsError):
        a.reserve("R100-all")
    assert not list((first/"results").iterdir())
    (first/"results"/"R200-all").symlink_to(second/"missing")
    with pytest.raises(FileExistsError):
        a.reserve("R200-all")
    assert not (second/"R200-all").exists()
