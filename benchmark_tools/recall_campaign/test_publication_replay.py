from pathlib import Path

import pytest

import audit_bundle
import publication_replay as replay


def test_inventory():
    names = {r["path"] for r in replay.inventory()}
    assert len(names) == len(list(audit_bundle.plot_paths()))
    for module in replay.RENDER:
        assert str(audit_bundle.PLOTS/(module+".py")) in names
    for i in range(1, 5):
        assert str(audit_bundle.PRIOR/f"Table_S{i}.tsv") in names
    for name in ("generation_repeats.tsv", "Family0022538.json", "figure_style.py"):
        assert str(audit_bundle.STYLE/name) in names
    assert not any(Path(n).suffix not in (".py", ".md", ".tsv", ".json") for n in names)


def test_masters(tmp_path):
    expected, new = tmp_path/"original", tmp_path/"rebuild"
    names = list(replay.products())
    assert len(set(names)) == len(names) == 6*(4+12+1)+2
    for root in expected, new:
        for name in names:
            path = root/name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_text(name)
    assert all(r["equal"] for r in replay.compare(expected, new))
    changed = "editable/Figure_2.svg"
    (new/changed).write_text("wrong")
    assert [r["file"] for r in replay.compare(expected, new) if not r["equal"]] == [changed]
    (new/changed).write_bytes(b"")
    with pytest.raises(ValueError, match="regular file"):
        list(replay.compare(expected, new))
    (new/changed).unlink()
    with pytest.raises(ValueError, match="regular file"):
        list(replay.compare(expected, new))
    (new/changed).symlink_to(expected/changed)
    with pytest.raises(ValueError, match="regular file"):
        list(replay.compare(expected, new))
