from io import BytesIO
import gzip
from pathlib import Path
import tarfile

import pytest

import input_catalog as catalog
import input_replay as replay


def test_catalog_matches_fixed_evidence():
    sources, files, matched = catalog.catalog()
    assert len(sources)==28 and len(files)==118
    assert [r["name"] for r in sources if r["status"]=="historical_copy_required"] == [
        "UP000186698_8355.fasta.gz"]
    assert [r["filename"] for r in files if r["operation"]=="gzip_remove_stops"] == ["Dani.fasta"]
    assert (matched["tp"],matched["fp"],matched["fn"]) == ("7272","48","80")


def test_reject_single_mismatched_input_copy():
    data = catalog.receipt("three_kingdoms_sonic_matched_assessment_21796")
    entries = [r for r in data["checked_records"] if Path(r["path"]).parts[-2:] == ("input","Dani.fasta")]
    assert len(entries) == 2
    files = {Path(r["path"]).name:r["sha256"] for r in data["checked_records"]
             if Path(r["path"]).parts[-2] == "input"}
    catalog.verified_sonic(data,files)
    entries[1]["sha256"] = "different"
    with pytest.raises(ValueError,match="matched-input"):
        catalog.verified_sonic(data,files)


def archive(folder, names):
    path = folder/"test.tar.gz"
    with tarfile.open(path,"w:gz") as tar:
        for name in names:
            t = tarfile.TarInfo(name)
            t.size = 4
            tar.addfile(t, BytesIO(b"good"))
    return path


def member(source):
    return {"A.fasta":dict(operation=source,filename="A.fasta",bytes=4)}


def test_exact_archive_member_only(tmp_path):
    name = "a/A.fasta"
    path = archive(tmp_path, ["b/A.fasta","a/A_DNA.fasta",name,"a/A_additional.fasta"])
    result = tmp_path/"staged"
    result.mkdir()
    replay.copy_archive(path,result,member(name))
    assert list(result.iterdir()) == [result/"A.fasta"]
    assert (result/"A.fasta").read_bytes() == b"good"


@pytest.mark.parametrize("names,key", [(["a/A.fasta"],"b/A.fasta"),
                                        (["a/A.fasta"]*2,"a/A.fasta"),
                                        (["../A.fasta"],"../A.fasta")])
def test_changed_archive_inventory(tmp_path,names,key):
    with pytest.raises(ValueError, match="QfO"):
        replay.copy_archive(archive(tmp_path,names),tmp_path,member(key))


def test_gzip_transform_only_on_intended_file(tmp_path):
    f = tmp_path/"raw.gz"
    f.write_bytes(gzip.compress(b"A*B"*29))
    target = tmp_path/"staged"
    replay.uncompress(f,target,"gzip_remove_stops")
    assert target.read_bytes()==b"AB"*29
    raw = tmp_path/"decompressed"
    replay.uncompress(f,raw,"gzip")
    assert raw.read_bytes()==b"A*B"*29
    f.write_bytes(gzip.compress(b"A*B"))
    with pytest.raises(ValueError,match="29"):
        replay.uncompress(f,tmp_path/"unexpected","gzip_remove_stops")


def test_never_use_stale_inputs_or_existing_destination(tmp_path,monkeypatch):
    with pytest.raises(FileExistsError):
        replay.stage("ob",tmp_path,tmp_path)
    sources, files, _ = catalog.catalog()
    stored = replay.verify.rows

    def read(table):
        if table=="R1022_downloads.tsv":
            return sources
        if table=="R1022_files.tsv":
            return files
        return stored(table)

    monkeypatch.setattr(replay.verify,"rows",read)
    with pytest.raises(ValueError,match="Need exact source"):
        replay.stage("ob8",tmp_path,tmp_path/"new")
    assert not (tmp_path/"new").exists()
