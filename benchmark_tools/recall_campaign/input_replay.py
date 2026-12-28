"""Recreate one exact study input from local downloads. Does not fetch data or run inference."""
import argparse
import gzip
import json
from pathlib import Path
import shutil
import sys
import tarfile
from tempfile import TemporaryDirectory

import standalone_check as verify


PILLARS = "37d5632e7c5329b0fcea3910f48f69f84c3a3723f246314388da17e060337557"
PROTEINS = dict(ob=251378, ob4=73266, ob8=165168, three=443217, qfo=984137, ygob=83404)


def select(study, table, key):
    data = [r for r in verify.rows(table) if r["study"] == study]
    if not data or len({r[key] for r in data}) != len(data):
        raise ValueError(f"{study}: missing or duplicate records in {table}")
    if any(Path(r[key]).name != r[key] or r[key] in ("", ".", "..") for r in data):
        raise ValueError(f"{study}: non-flat names")
    return {r[key]:r for r in data}


def copy_archive(source, target, files):
    # Bind archive names to exact expected study members; never extract an archive path.
    wanted = {r["operation"]:r for r in files.values()}
    if not wanted or len(wanted) != len(files):
        raise ValueError("QfO member inventory")
    seen = set()
    with gzip.open(source, "rb") as gz, tarfile.open(fileobj=gz, mode="r|", bufsize=2**20) as tar:
        for member in tar:
            row = wanted.get(member.name)
            if not row:
                continue
            name = row["filename"]
            if (not member.isfile() or member.name in seen or member.size != int(row["bytes"])
                    or member.name.startswith("/") or ".." in member.name.split("/")
                    or member.name.split("/")[-1] != name or Path(name).name != name):
                raise ValueError(f"Unexpected QfO member: {member.name}")
            with tar.extractfile(member) as entry, (target/name).open("xb") as dest:
                shutil.copyfileobj(entry, dest, length=2**20)
            seen.add(member.name)
        if seen != set(wanted):
            raise ValueError("Missing corrected QfO member")


def uncompress(src, dst, operation):
    if operation not in ("gzip", "gzip_remove_stops"):
        raise ValueError("Unknown transformation")
    total = 0
    with gzip.open(src, "rb") as archive, dst.open("xb") as out:
        for block in iter(lambda: archive.read(2**20), b""):
            if operation == "gzip_remove_stops":
                total += block.count(b"*")
                block = block.replace(b"*", b"")
            out.write(block)
    if operation == "gzip_remove_stops" and total != 29:
        raise ValueError("Expected exactly 29 stop symbols")


def prepare_yeast(folder, target, records):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from benchmark_tools.prepare_ygob_validation import prepare

    source = [{"path":k, "sha256":v["sha256"]} for k,v in records.items()]
    with TemporaryDirectory(dir=target.parent) as work:
        tmp = Path(work)
        audit = tmp/"source.json"
        audit.write_text(json.dumps({"candidate_inputs":source}))
        result = prepare(folder, tmp/"ygob", audit)
        if (result["reference"]["sha256"] != PILLARS or result["reference_groups"] != 10250
                or result["reference_genes"] != 83391):
            raise ValueError("Different YGOB reference")
        (tmp/"ygob/input").rename(target)


def stage(dataset, downloads, target):
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"Destination must be new: {target}")
    study = "ob" if dataset in ("ob4", "ob8") else dataset
    sources = select(study, "R1022_downloads.tsv", "name")
    records = select(study, "R1022_files.tsv", "filename")
    expected = {r["filename"]:r["sha256"] for r in verify.rows("R696_inputs.tsv")
                if r["dataset"] == dataset}
    if (len(expected) != verify.SIZES[dataset] or len(records) != verify.SIZES[study] or
            any(records[k]["sha256"] != v for k,v in expected.items())):
        raise ValueError(f"{dataset}: different study inventory")
    # Check every source before creating output, including for the nested designs.
    for key, row in sources.items():
        f = downloads/key
        if (not f.is_file() or f.stat().st_size != int(row["bytes"])
                or verify.digest(f) != row["sha256"]):
            raise ValueError(f"Need exact source {key}: {row['status']} ({row['sha256']})")
    if study == "ygob":
        prepare_yeast(downloads, target, sources)
    else:
        target.mkdir()
        if study == "qfo":
            archive, = sources
            copy_archive(downloads/archive, target, records)
        else:
            for key in expected:
                row = records[key]
                src = downloads/sources[row["source"]]["name"]
                if study == "three":
                    uncompress(src, target/key, row["operation"])
                elif study == "ob" and row["operation"] == "unchanged":
                    with src.open("rb") as raw, (target/key).open("xb") as out:
                        shutil.copyfileobj(raw, out)
                else:
                    raise ValueError("Unknown input")
    stamp = verify.inputs(target, expected)
    result = []
    for key in sorted(expected):
        staged = target/key
        if staged.stat().st_size != int(records[key]["bytes"]):
            raise ValueError("Unexpected stage size")
        with staged.open("rb") as stream:
            count = sum(line.startswith(b">") for line in stream)
        result.append(dict(design=dataset, filename=key, proteins=count, bytes=staged.stat().st_size,
                           sha256=expected[key], input_manifest=stamp))
    if sum(r["proteins"] for r in result) != PROTEINS[dataset]:
        raise ValueError("Different protein count")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", choices=verify.SIZES)
    p.add_argument("downloads", type=Path)
    p.add_argument("target", type=Path)
    args = p.parse_args()
    checked = stage(args.study, args.downloads, args.target)
    print(len(checked), "FASTA files", sum(r["proteins"] for r in checked), "proteins",
          checked[0]["input_manifest"])
