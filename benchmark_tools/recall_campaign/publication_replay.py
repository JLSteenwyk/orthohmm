"""Independently regenerate the named masters from the compact export, not the checkout."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import audit_bundle as packet
from audit_space import reserve
from common import digest, task_cpus, write
from report import table


RENDER = """workflow aggregate frontiers transfer conditions families expansion scaling
    losses simulation_panel taxon_panel search_panel price_panel direct_panel overview legend tables
    verify_tables""".split()
FINISH = ("evidence", "verify_supplement", "plate_book", "publication_package")
KEYS = ("GA", *map(str, range(1, 5)), *("S"+str(i) for i in range(1, 14)))
BOOK = ("Supplementary_Data.pdf", "OrthoHMM2_Figures_and_Supplement.zip",
        "evidence/verification.json", "evidence/tables.json", "evidence/Graphics_exports.tsv",
        *(f"evidence/Figure_{i}.readback.json" for i in (2, 3, 4)))


def filename(key):
    return "graphical_abstract" if key == "GA" else "Figure_"+key


def iris_receipts(reviewed, fresh):
    """Reuse only the Iris preflight reports, never a previous rendering or book."""
    receipts = {}
    for key in KEYS:
        relative = Path("iris")/key/"report.json"
        stamp = check(reviewed, relative)
        raw = (reviewed/relative).read_bytes()
        record = json.loads(raw)
        fingerprint = check(fresh, filename(key)+".pdf")
        if (sha256(raw).hexdigest() != stamp or record.get("sha256") != fingerprint
                or record.get("fixes") != []):
            raise ValueError(("Stale or failed preflight", key))
        dest = fresh/relative
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("xb") as f:
            f.write(raw)
        receipts[key] = stamp
    return receipts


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


def products(with_book=False):
    for key in KEYS:
        stem = filename(key)
        for ext in ("pdf", "png", "svg"):
            yield stem+"."+ext
        yield "editable/"+stem+".svg"
        for part in ("caption", "alt"):
            yield f"evidence/Figure_{key}.{part}.txt"
    yield "Supplementary_Tables.xlsx"
    yield "Supplementary_Tables.zip"
    if with_book:
        yield from BOOK


def check(root, relative):
    file = root/relative
    if not file.is_file() or file.resolve() != file or not file.stat().st_size:
        raise ValueError(("Expected a nonempty regular file", relative))
    return digest(file)


def compare(expected, fresh, with_book=False):
    for relative in products(with_book):
        before, after = check(expected, relative), check(fresh, relative)
        yield dict(file=relative, bytes=(fresh/relative).stat().st_size,
                   original=before, rebuilt=after, equal=before == after)


def regenerate(root, reviewed=None):
    archive, source, out = root/"source.zip", root/"tree", root/"products"
    out.mkdir()
    packet.build(archive)
    with ZipFile(archive) as z:
        z.extractall(source)  # Only the export just built here.
    subprocess.run(["sha256sum", "--quiet", "-c", "SHA256SUMS"], cwd=source, check=True)
    env = {k: os.environ[k] for k in ("HOME", "PATH", "LANG") if k in os.environ}
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               MPLBACKEND="Agg", MPLCONFIGDIR=str(root/"matplotlib"), TMPDIR=str(root))

    def launch(script):
        print("Building", script, flush=True)
        subprocess.run([sys.executable, "-E", "-s", "-B", script+".py", out],
                       cwd=source/packet.PLOTS, env=env, check=True)

    for script in RENDER:
        launch(script)
    receipts = {}
    if reviewed is not None:
        receipts = iris_receipts(reviewed, out)
        for script in FINISH:
            launch(script)
    return out, digest(archive), receipts


def run(label, expected, with_book=False):
    if task_cpus() != 1:
        raise ValueError("One CPU required for figure replay")
    dest, scratch, space = reserve(label)
    with TemporaryDirectory(dir=scratch) as folder:
        new, archive, receipts = regenerate(Path(folder), expected.resolve() if with_book else None)
        records = list(compare(expected.resolve(), new, with_book))
        table(dest/"products.tsv", records)
        failed = [r["file"] for r in records if not r["equal"]]
        if failed:
            raise ValueError(("Changed exports", failed))
        write(dest/"verified.json", dict(dataset="all", job=os.environ["SLURM_JOB_ID"],
              code=digest(__file__), bundle=digest(packet.__file__), archive=archive, iris_reports=receipts,
              storage=space,
              files={"products.tsv":digest(dest/"products.tsv")}))
        print(len(records), "identical assets")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("label")
    parser.add_argument("expected", type=Path)
    parser.add_argument("--with-book", action="store_true",
                        help="Reuse matching Iris reports and reproduce the supplement and delivery ZIP")
    args = parser.parse_args()
    run(args.label, args.expected, args.with_book)
