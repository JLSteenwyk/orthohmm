from hashlib import sha256
import re
import zipfile

import pytest

import audit_bundle


def test_packet_is_deterministic_and_self_contained(tmp_path):
    paths = []
    for name in ("first","second"):
        dest = tmp_path/(name+".zip")
        audit_bundle.build(dest)
        paths.append(dest)
    assert paths[0].read_bytes()==paths[1].read_bytes()
    with pytest.raises(FileExistsError):
        audit_bundle.build(paths[0])
    with zipfile.ZipFile(paths[0]) as z:
        files = {p.as_posix() for p in audit_bundle.paths()} | {"README.md"}
        assert set(z.namelist())==files | {"SHA256SUMS"}
        report = z.read(str(audit_bundle.SUBDIR/"REPORT.md")).decode()
        for name in re.findall(r"\]\(([^)#]+)", report):
            if not name.startswith("https://"):
                assert (audit_bundle.SUBDIR/name).as_posix() in files
        for row in z.read("SHA256SUMS").decode().splitlines():
            h,f = row.split("  ")
            files.remove(f)
            assert sha256(z.read(f)).hexdigest()==h
        assert not files
