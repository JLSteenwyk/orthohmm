import hashlib
from io import BytesIO
from pathlib import Path

import pytest

from scripts import build_leiden_wheel as builder


def test_checksum_required_before_extraction(monkeypatch, tmp_path):
    monkeypatch.setattr(builder, "urlopen", lambda url, timeout: BytesIO(b"changed"))
    monkeypatch.setattr(builder.subprocess, "run", lambda *a, **k: pytest.fail("unexpected extraction"))
    with pytest.raises(ValueError, match="checksum mismatch"):
        builder.unpack(builder.LEIDEN_CORE, tmp_path / "source")


def test_verified_source_uses_private_directory(monkeypatch, tmp_path):
    data = b"source"
    monkeypatch.setattr(builder, "urlopen", lambda url, timeout: BytesIO(data))

    def extract(cmd, *, cwd, check):
        assert check and cmd[:4] == ["cmake", "-E", "tar", "xzf"]
        assert Path(cmd[-1]).read_bytes() == data
        (cwd / "package").mkdir()

    monkeypatch.setattr(builder.subprocess, "run", extract)
    path = builder.unpack(("url", hashlib.sha256(data).hexdigest()), tmp_path / "source")
    assert path == tmp_path / "source" / "package"


def test_both_native_libraries_built_in_release_mode(monkeypatch, tmp_path):
    commands = []
    monkeypatch.setattr(builder, "unpack", lambda source, directory: directory)
    monkeypatch.setattr(builder.subprocess, "run", lambda cmd, check: commands.append(cmd))
    builder.build_wheel(tmp_path, tmp_path / "out", 3)
    graph, build_graph, leiden, build_leiden, wheel = commands
    for configure in (graph, leiden):
        assert "-DCMAKE_BUILD_TYPE=Release" in configure
        assert "-DBUILD_SHARED_LIBS=OFF" in configure
        assert "-DCMAKE_POSITION_INDEPENDENT_CODE=ON" in configure
    for build in (build_graph, build_leiden):
        assert build[-2:] == ["--parallel", "3"]
    assert wheel[1:4] == ["-m", "pip", "wheel"]
    assert "--no-deps" in wheel
