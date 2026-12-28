import json
import zipfile

import pytest

import source_install as install
import source_package as kit


def test_headers_bytes_and_no_overwrite(tmp_path):
    data = {"readme": b"original", "R138/orthohmm/test.py": b"sample"}
    a, b = tmp_path/"a.zip", tmp_path/"b.zip"
    assert kit.export(a, data) == kit.export(b, dict(reversed(list(data.items()))))
    with pytest.raises(FileExistsError):
        kit.export(a, data)
    with pytest.raises(ValueError, match="Changed archive member"):
        kit.verify(a, dict(data, readme=b"changed"))
    with zipfile.ZipFile(a, "a") as packet:
        packet.writestr("local", b"not requested")
    with pytest.raises(ValueError, match="inventory"):
        kit.verify(a, data)


@pytest.mark.parametrize("role", ["R138", "R540", "R961"])
def test_manifest_binds_sources_and_role(tmp_path, monkeypatch, role):
    monkeypatch.setattr(kit, "HERE", tmp_path)
    path = tmp_path / f"{role}_frozen.json"
    files = {"setup.py": b"set", "orthohmm/core.py": b"core", "LICENSE.md": b"MIT"}
    record = dict(app="tested", dirty=False, sources={k:kit.sha(v) for k, v in files.items()
                                                       if k != "LICENSE.md"})
    path.write_text(json.dumps(record))
    kit.validate(role, "tested", files)
    for commit, changed in (("other", files), ("tested", {}),
                            ("tested", {**files, "setup.py": b"set!"})):
        with pytest.raises(ValueError, match="manifest"):
            kit.validate(role, commit, changed)
    path.write_text(json.dumps(dict(record, dirty=True)))
    with pytest.raises(ValueError, match="manifest"):
        kit.validate(role, "tested", files)


def test_control_revision_cannot_be_inferred_from_version():
    kit.validate("control", kit.ROLES["control"][0], {})
    with pytest.raises(ValueError, match="Control"):
        kit.validate("control", kit.ROLES["R138"][0], {})


def test_native_hash_not_inferred_from_successful_import(monkeypatch, tmp_path):
    monkeypatch.setattr(install, "expected_files", lambda _: {"a.so": "control"})
    monkeypatch.setattr(install.wheels, "check_files", lambda *_: {"a.so": "different"})
    with pytest.raises(ValueError, match="native"):
        install.check_payload("control", tmp_path, {})


def test_pinned_application_sources():
    app = kit.HERE.parents[2] / "orthohmm-application"
    if not (app / ".git").exists():
        pytest.skip("Application checkout not adjacent to research checkout")
    data = kit.inventory(app)
    for role, (commit, _) in kit.ROLES.items():
        assert f"{role}/LICENSE.md" in data and commit.encode() in data["REVISIONS.tsv"]
    assert not any(k.endswith((".so", ".pyc", ".faa")) or "tests/" in k for k in data)
    for row in data["SHA256SUMS"].decode().splitlines():
        sha, name = row.split("  ")
        assert sha == kit.sha(data[name])
