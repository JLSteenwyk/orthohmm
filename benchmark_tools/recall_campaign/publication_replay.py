"""Independently regenerate the named masters from the compact export, not the checkout."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import audit_bundle as packet
from common import REC, digest, write
from report import table


RENDER = """workflow aggregate frontiers transfer conditions families expansion scaling
    losses simulation_panel taxon_panel search_panel price_panel overview legend tables
    verify_tables""".split()


def inventory():
    payload = dict(packet.files())
    entries = []
    for p in sorted(packet.plot_paths()):
        data = payload[p.as_posix()]
        if not data:
            raise ValueError(p)
        if p.suffix == ".py":
            compile(data, p.name, "exec")
        entries.append(dict(path=p.as_posix(), size=len(data), sha256=sha256(data).hexdigest()))
    return entries


def products():
    for key in ["GA", *map(str, range(1, 5)), *("S"+str(i) for i in range(1, 13))]:
        stem = "graphical_abstract" if key == "GA" else "Figure_"+key
        for ext in ("pdf", "png", "svg"):
            yield stem+"."+ext
        yield "editable/"+stem+".svg"
        for part in ("caption", "alt"):
            yield f"evidence/Figure_{key}.{part}.txt"
    yield "Supplementary_Tables.xlsx"
    yield "Supplementary_Tables.zip"


def check(root, relative):
    file = root/relative
    if not file.is_file() or file.resolve() != file or not file.stat().st_size:
        raise ValueError(("Expected a nonempty regular file", relative))
    return digest(file)


def compare(expected, fresh):
    for relative in products():
        before, after = check(expected, relative), check(fresh, relative)
        yield dict(file=relative, bytes=(fresh/relative).stat().st_size,
                   original=before, rebuilt=after, equal=before == after)


def regenerate(root):
    archive, source, out = root/"source.zip", root/"tree", root/"products"
    out.mkdir()
    packet.build(archive)
    with ZipFile(archive) as z:
        z.extractall(source)  # Only the export just built here.
    subprocess.run(["sha256sum", "--quiet", "-c", "SHA256SUMS"], cwd=source, check=True)
    env = {k: os.environ[k] for k in ("HOME", "PATH", "LANG") if k in os.environ}
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               MPLBACKEND="Agg", MPLCONFIGDIR=str(root/"matplotlib"), TMPDIR=str(root))
    for script in RENDER:
        print("Building", script, flush=True)
        subprocess.run([sys.executable, "-E", "-s", "-B", script+".py", out],
                       cwd=source/packet.PLOTS, env=env, check=True)
    return out, digest(archive)


def run(label, expected):
    dest = REC/"results"/label
    dest.mkdir()
    with TemporaryDirectory(dir=REC/"tmp") as folder:
        new, archive = regenerate(Path(folder))
        records = list(compare(expected.resolve(), new))
        table(dest/"products.tsv", records)
        failed = [r["file"] for r in records if not r["equal"]]
        if failed:
            raise ValueError(("Changed exports", failed))
        write(dest/"verified.json", dict(dataset="all", job=os.environ["SLURM_JOB_ID"],
              code=digest(__file__), bundle=digest(packet.__file__), archive=archive,
              files={"products.tsv":digest(dest/"products.tsv")}))
        print(len(records), "identical assets")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("label")
    parser.add_argument("expected", type=Path)
    args = parser.parse_args()
    run(args.label, args.expected)
