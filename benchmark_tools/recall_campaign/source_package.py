"""Export only the application sources needed for the four recall-study builds."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tarfile
import zipfile


HERE = Path(__file__).resolve().parent
ROLES = {
    "control": ("e5c44d897f46a50435c0d4aadfd3f2d2aee9dfdb", "Canonical control"),
    "R138": ("967f2b39a245eccf7f3b0a963c7071162ae4e53a", "Selected recovery comparison"),
    "R540": ("f9409c9d112710883f15335dc6853a5f55160ca8", "Deployment replay"),
    "R961": ("508da156359b215bc2b35bc63097ddb2dacd809b", "Subsequent consistency check"),
}
EXTRAS = ("CITATION.cff", "LICENSE.md", "README.md", "MANIFEST.in", "requirements.txt",
          "orthohmm-runner.py", "scripts/build_leiden_wheel.py")
README = """OrthoHMM2: HMM-centered orthology inference

Application source snapshots, not a new release. See REVISIONS.tsv.
The headline biological comparison uses control vs R138, not the latest
commit. Recovery is optional in R138, R540 and R961. A later build is
not a substitute for the analyzed revision. Version strings alone do
not identify the code. See LICENSE.md inside each source folder.

Check from this directory with sha256sum -c SHA256SUMS. Use one clean
Python environment per revision. For example, to install R138:
  python3.10 -m venv env-R138
  . env-R138/bin/activate
  python -m pip install './R138[phylogeny]'
  python -m orthohmm --help

Native CPU kernels require a C compiler and OpenMP. For Phy, supply
MAFFT and FastTree on PATH. See the per-revision README. The optional
Leiden build helper is included. No installed binaries, test fixtures,
third-party tools, benchmark inputs or research outputs are included.
For the complete application tree and tests see the indicated commits
of https://github.com/JLSteenwyk/orthohmm . The research companion is
benchmark_tools/recall_campaign on research/recall-20261225. Consult
REPRODUCE.md for exact dependencies, inputs, commands and product
checks. Installation alone does not demonstrate equivalence.
"""


def sha(data):
    return hashlib.sha256(data).hexdigest()


def sources(app, commit):
    blob = subprocess.check_output(["git", "archive", "--format=tar", commit, "--",
                                    *EXTRAS, "setup.py", "orthohmm"], cwd=app)
    files = {}
    with tarfile.open(fileobj=io.BytesIO(blob), mode="r:") as tar:
        for entry in tar:
            if entry.isdir():
                continue
            path = entry.name
            code = path.startswith("orthohmm/") and path.endswith((".py", ".c", ".cu"))
            if (not entry.isfile() or path in files or not (code or path == "setup.py" or path in EXTRAS)
                    or ".." in Path(path).parts or any(c in path for c in "\t\r\n\\")):
                raise ValueError(f"Unexpected source: {path}")
            files[path] = tar.extractfile(entry).read()
    if not set(EXTRAS).union({"setup.py", "orthohmm/__main__.py"}) <= files.keys():
        raise ValueError("Missing distribution files")
    return files


def validate(role, commit, files):
    if role == "control":
        with (HERE / "R179_plan.tsv").open() as f:
            rows = [r for r in csv.DictReader(f, delimiter="\t") if r["arm"] == "control"]
        if len(rows) != 18 or {r["revision"] for r in rows} != {commit}:
            raise ValueError("Control not in the original comparison")
    else:
        frozen = json.loads((HERE / f"{role}_frozen.json").read_text())
        source = {k: sha(v) for k, v in files.items() if k not in EXTRAS}
        if (frozen["app"] != commit or frozen["dirty"] is not False
                or source != frozen["sources"]):
            raise ValueError(f"{role} does not match its source manifest")


def inventory(app):
    data = {"README.txt": README.encode()}
    revisions = ["folder\tcommit\tuse\tfiles"]
    for role, (commit, use) in ROLES.items():
        files = sources(app, commit)
        validate(role, commit, files)
        revisions.append(f"{role}\t{commit}\t{use}\t{len(files)}")
        data.update({f"{role}/{k}": v for k, v in files.items()})
    data["REVISIONS.tsv"] = ("\n".join(revisions) + "\n").encode()
    data["SHA256SUMS"] = "".join(f"{sha(data[k])}  {k}\n" for k in sorted(data)).encode()
    return data


def verify(path, expected):
    with zipfile.ZipFile(path) as packet:
        if packet.namelist() != sorted(expected):
            raise ValueError("Unexpected source archive inventory")
        for name, content in expected.items():
            if packet.read(name) != content:
                raise ValueError(f"Changed archive member: {name}")
    return sha(path.read_bytes())


def export(path, files):
    # Fixed ZIP headers and stored bytes avoid dependence on clock or compressor version.
    with zipfile.ZipFile(path, "x") as packet:
        for name, data in sorted(files.items()):
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            packet.writestr(info, data)
    return verify(path, files)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("application", type=Path, help="Git checkout with all four commits")
    p.add_argument("zip", type=Path, help="New archive, or an existing one with --check")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    print((verify if args.check else export)(args.zip, inventory(args.application)))
