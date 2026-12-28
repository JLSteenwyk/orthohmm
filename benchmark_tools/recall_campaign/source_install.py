"""R1021: rebuild all four application snapshots from the study source ZIP."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from zipfile import ZipFile

from common import BUILD, HERE, REC, SPEED, digest, read, task_cpus, write
from report import table
import source_package as kit
import wheel_build as wheels


def expected_files(role):
    if role == "control":
        return wheels.runtime()["identity"]["builds"]["new"]
    return read(HERE / f"{role}_frozen.json")["files"]


def check_payload(role, root, probe):
    expected = expected_files(role)
    installed = wheels.check_files(root / "orthohmm", expected)
    if any(v != expected[p] for p, v in installed.items()):
        raise ValueError(f"Different native code in {role}")
    binaries = {root / "orthohmm" / k for k in installed if k.endswith(".so")}
    leiden = Path(probe["leiden"]).resolve()
    if (Path(probe["module"]).resolve() != root/"orthohmm/__init__.py"
            or {Path(lib).resolve() for lib in probe["libraries"]} != binaries
            or leiden.parent != root/"leidenalg" or digest(leiden) != wheels.release()["leiden"]
            or not probe["avx2"] or not probe["jit"]):
        raise ValueError(f"Unexpected loaded build for {role}")
    return installed


def build(work, src, role):
    work.mkdir()
    site = work / "site"
    compiler = dict(PATH="/usr/bin:/bin", CC="/usr/bin/gcc", ORTHOHMM_CPU_TARGET="native",
                    PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", HOME=str(work),
                    TMPDIR=str(work))
    pip = [sys.executable, "-m", "pip"]
    options = ["--no-deps", "--no-index", "--no-cache-dir", "--disable-pip-version-check"]
    subprocess.run(pip + ["wheel", *options, "--no-build-isolation", "-w", str(work), "."],
                   cwd=src, env=compiler, check=True)
    wheel, = work.glob("*.whl")
    subprocess.run(pip + ["install", *options, "--target", str(site), str(wheel)],
                   cwd=work, env=compiler, check=True)
    for name in ("leidenalg", "leidenalg-0.11.0.dist-info"):
        shutil.copytree(BUILD / name, site / name, ignore=shutil.ignore_patterns("__pycache__"))
    env = wheels.environ(site, work, 1, True)
    probe = json.loads(subprocess.check_output([sys.executable, "-c", wheels.PROBE],
                                               cwd=work, env=env))
    files = check_payload(role, site, probe)
    help_text = subprocess.check_output([sys.executable, "-m", "orthohmm", "--help"],
                                        cwd=work, env=env, stderr=subprocess.STDOUT)
    has_option = b"--family_recovery" in help_text
    if b"--phylogeny" not in help_text or has_option != (role != "control"):
        raise ValueError("CLI does not match the intended study role")
    write(work / "probe.json", dict(probe=probe, files=files))
    return dict(role=role, app=kit.ROLES[role][0], cpu_files=len(files),
                libraries=len(probe["libraries"]), family_recovery_option=has_option,
                cli=kit.sha(help_text), wheel=digest(wheel), probe=digest(work/"probe.json"),
                **{Path(k).stem: v for k, v in files.items() if k.endswith(".so")})


def run(label):
    if task_cpus() != 1 or not label.endswith("-all") or shutil.disk_usage(REC).free < 200 * 2**30:
        raise ValueError("Allocation, destination or disk budget")
    dest = REC / "results" / label
    dest.mkdir()
    app = HERE.parents[2] / "orthohmm-application"
    data = kit.inventory(app)
    archive = dest / "OrthoHMM2_Source.zip"
    fingerprint = kit.export(archive, data)
    for name, content in data.items():
        if name.startswith("control/"):
            if (SPEED / "head35/application" / name.split("/", 1)[1]).read_bytes() != content:
                raise ValueError(f"Control checkout mismatch: {name}")
    if kit.verify(archive, kit.inventory(app)) != fingerprint:
        raise ValueError("Source archive changed before use")
    with ZipFile(archive) as packet:
        packet.extractall(dest / "sources")
    subprocess.run(["sha256sum", "--check", "--quiet", "SHA256SUMS"],
                   cwd=dest / "sources", check=True)
    rows = [dict(archive=fingerprint, **build(dest / role, dest / "sources" / role, role))
            for role in kit.ROLES]
    table(dest / "builds.tsv", rows)
    write(dest / "verified.json", dict(dataset="all", job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__), builder=digest(kit.__file__), wheel_build=digest(wheels.__file__),
          gcc=digest("/usr/bin/gcc"), files={k.name: digest(k) for k in (archive, dest/"builds.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
