from hashlib import sha256
import json
from pathlib import Path

import pytest

import audit_bundle
import publication_replay as replay


def test_inventory():
    names = {r["path"] for r in replay.inventory()}
    assert len(names) == len(list(audit_bundle.plot_paths()))
    for module in [*replay.RENDER, *replay.FINISH]:
        assert str(audit_bundle.PLOTS/(module+".py")) in names
    for i in range(1, 5):
        assert str(audit_bundle.PRIOR/f"Table_S{i}.tsv") in names
    for name in ("generation_repeats.tsv", "Family0022538.json", "figure_style.py"):
        assert str(audit_bundle.STYLE/name) in names
    assert not any(Path(n).suffix not in (".py", ".md", ".tsv", ".json") for n in names)


def test_masters(tmp_path):
    expected, new = tmp_path/"original", tmp_path/"rebuild"
    names = list(replay.products())
    assert len(set(names)) == len(names) == 6*(4+13+1)+2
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


def test_book_products(tmp_path):
    fresh, expected = tmp_path/"fresh", tmp_path/"expected"
    names = list(replay.products(with_book=True))
    assert len(set(names)) == len(names) == len(list(replay.products()))+8
    for root in (fresh, expected):
        for name in names:
            path = root/name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_text(name)
    assert all(r["equal"] for r in replay.compare(expected, fresh, True))
    changed = "Supplementary_Data.pdf"
    (fresh/changed).write_bytes(b"wrong")
    assert [r["file"] for r in replay.compare(expected, fresh, True) if not r["equal"]] == [changed]
    assert all(r["equal"] for r in replay.compare(expected, fresh))


@pytest.mark.parametrize("issue", ["digest", "fixes", "missing", "clean"])
def test_report_reuse_only_on_matching_preflight(tmp_path, issue):
    fresh, expected = tmp_path/"fresh", tmp_path/"expected"
    fresh.mkdir()
    stamps = {}
    for key in replay.KEYS:
        name = replay.filename(key)+".pdf"
        (fresh/name).write_text(name)
        source = expected/"iris"/key/"report.json"
        source.parent.mkdir(parents=True)
        data = dict(sha256=sha256(name.encode()).hexdigest(), fixes=[])
        if key == "1":
            if issue=="missing":
                continue
            if issue=="digest":
                data["sha256"] = "0"*64
            if issue=="fixes":
                data["fixes"] = ["Change the font"]
        source.write_text(json.dumps(data))
        stamps[key] = sha256(source.read_bytes()).hexdigest()
        (source.parent/"not-an-input").write_text("unneeded")
    if issue!="clean":
        with pytest.raises(ValueError):
            replay.iris_receipts(expected, fresh)
    else:
        assert replay.iris_receipts(expected, fresh) == stamps
        assert not list(fresh.rglob("not-an-input"))
        with pytest.raises(FileExistsError):
            replay.iris_receipts(expected, fresh)
