"""Fresh paired CLI diagnostics on the three external panels, never timing samples."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from compare_profiles import compare
from panel_check import validate
from panel_run import CORES, check_cli_settings, files_in, save, scope
from profile_cli import digest, pin_cores, prepared_inputs


HERE = Path(__file__).resolve()
PANELS = {
    # Provenance manifests already used in replay_ygob, replay_three and canonical_qfo.
    "ygob": (16, 83404, "benchmarks/work/ygob_validation_v1/input",
             "benchmarks/results/ygob_validation_v1/satellite_v2",
             "784b64956cf7664a7233d5411cc8b521eb22cf45d61c5a5c3f12c041eb16e7f1"),
    "three": (12, 443217, "three_kingdoms/input",
              "three_kingdoms/results/parity_20260907/orthohmm_phylogeny_satellite_v2/output",
              "04852074bfaf4f67f5c8391040ba7abfa962cc2c72ecc8539ac77dce20bc4d81"),
    "qfo": (78, 984137, "benchmarks/work/qfo_corrected_inputs_20260918",
            "benchmarks/results/canonical_downstream_r1_v1_20261014/QfO/canonical/native",
            "bdc912ebb214d5280d7df85c9dc40d0ebb95511a273f294b8393e1eb9f7a6d48"),
}
ARMS = ("base", "new")
MODES = ("seq", "phy")


def read(path):
    return json.loads(path.read_text())


def inputs(archive, dataset):
    count, _, source, native, checksum = PANELS[dataset]
    manifest = archive/native/"orthohmm_phylogeny/provenance_manifest.json"
    if digest(manifest) != checksum:
        raise ValueError("Changed input provenance")
    rows = read(manifest)["input_proteomes"]
    expected = {row["filename"]: row["sha256"] for row in rows}
    if (len(rows) != count or len(expected) != count or
            {p.name for p in (archive/source).glob("*.fasta")} != set(expected)):
        raise ValueError("Unexpected proteome inventory")
    return archive/source, expected


def environment(spec, arm, folder):
    return dict(os.environ, PATH=spec["path"], PYTHONPATH=spec[arm],
                CUDA_VISIBLE_DEVICES="", NUMPY_MADVISE_HUGEPAGE="0", PYTHONHASHSEED="0",
                OMP_NUM_THREADS="4", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                NUMBA_NUM_THREADS="4", NUMBA_CACHE_DIR=str(folder/"cache"),
                TMPDIR=str(folder/"tmp"), PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")


def identity(panel, arm, folder):
    spec = panel["spec"]
    frozen = panel["identity"]
    prefix = Path(spec[arm])
    env = environment(spec, arm, folder)
    tools = [spec["python"], *(shutil.which(name, path=env["PATH"]) for name in ("mafft", "FastTree"))]
    if (files_in(prefix/"orthohmm") != frozen["builds"][arm] or
            any(not path or digest(Path(path)) != frozen["files"][path] for path in tools)):
        raise ValueError("Different application build or tools")
    # The stock and release Leiden builds report the same version.
    probe = ("import json,orthohmm,leidenalg,igraph;"
             "print(json.dumps([orthohmm.__file__,leidenalg._c_leiden.__file__,"
             "leidenalg.__version__,igraph.__version__,igraph.__igraph_version__]))")
    app, lib, *versions = json.loads(subprocess.check_output(
        [spec["python"], "-c", probe], cwd=folder, env=env, text=True))
    library = Path(lib)
    if Path(app).parent != prefix/"orthohmm" or versions != ["0.11.0", "1.0.0", "1.0.0"]:
        raise ValueError("Unexpected application or graph runtime")
    if arm == "new" and (library.parent != prefix/"leidenalg" or
                         files_in(library.parent) != frozen["builds"]["leiden"]):
        raise ValueError("Expected frozen release Leiden")
    return dict(tools=tools, extension=lib, sha256=digest(library), versions=versions)


def prepare(root, timing, checksum):
    if digest(timing) != checksum:
        raise ValueError("Timing freeze changed")
    panel = read(timing)
    spec = panel["spec"]
    if not spec.get("head_to_head") or spec["gene_strategy"] != "auto" or spec["famsa"]:
        raise ValueError("Expected the four-arm production freeze")
    root.mkdir()
    (root/"jobs").mkdir()
    runtimes = {arm: identity(panel, arm, root) for arm in ARMS}
    if runtimes["base"]["sha256"] == runtimes["new"]["sha256"]:
        raise ValueError("Expected separate stock and release Leiden builds")
    for dataset in PANELS:
        source, expected = inputs(Path(spec["archive"]), dataset)
        stage = root/dataset
        stage.mkdir()
        for name in sorted(expected):
            (stage/name).symlink_to((source/name).resolve(strict=True))
        if prepared_inputs(stage, len(expected))[1] != expected:
            raise ValueError("Different input hashes: " + dataset)
    save(root/"transfer.json", dict(timing=str(timing), checksum=checksum, runtimes=runtimes,
                                    runner=digest(HERE), profiler=digest(HERE.with_name("profile_cli.py"))))
    print(digest(root/"transfer.json"))


def checked(root, checksum):
    if digest(root/"transfer.json") != checksum:
        raise ValueError("Transfer freeze changed")
    record = read(root/"transfer.json")
    panel = Path(record["timing"])
    if (digest(panel) != record["checksum"] or digest(HERE) != record["runner"] or
            digest(HERE.with_name("profile_cli.py")) != record["profiler"]):
        raise ValueError("Changed panel or diagnostics")
    return read(panel), record["runtimes"]


def run(root, panel, runtimes, dataset, mode):
    scope()
    cpus = pin_cores(CORES)
    spec = panel["spec"]
    size = PANELS[dataset][0]
    _, expected = inputs(Path(spec["archive"]), dataset)
    folder = root/f"{dataset}-{mode}"
    folder.mkdir()
    for arm in ARMS:
        if prepared_inputs(root/dataset, size)[1] != expected:
            raise ValueError("Staged inputs changed")
        work = folder/arm
        work.mkdir()
        for name in ("cache", "tmp"):
            (work/name).mkdir()
        if identity(panel, arm, work) != runtimes[arm]:
            raise ValueError("Different runtime")
        cmd = [spec["python"], str(HERE.with_name("profile_cli.py")), spec["archive"],
               str(work/"result"), str(size), mode, "--prepared-input", str(root/dataset)]
        with (work/"native.log").open("xb") as log:
            subprocess.run(cmd, cwd=work, env=environment(spec, arm, work),
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        info = read(work/"result/manifest.json")
        if (info["cpus"] != cpus or info["job"] != os.environ["SLURM_JOB_ID"] or
                identity(panel, arm, work) != runtimes[arm]):
            raise ValueError("Allocation or runtime changed")
    result = audit(folder, panel, runtimes, dataset, mode)
    save(folder/"comparison.json", result)
    print(json.dumps(result, indent=2))
    if result["differences"]:
        raise ValueError("Nonidentical inference")


def evidence(folder, panel, runtime, dataset, mode, arm):
    manifest = read(folder/"manifest.json")
    spec = panel["spec"]
    size, genes = PANELS[dataset][:2]
    _, expected = inputs(Path(spec["archive"]), dataset)
    if (("--phylogeny" in manifest["flags"]) != (mode == "phy") or
            manifest["package"] != str(Path(spec[arm])/"orthohmm") or
            manifest["code"] != panel["identity"]["builds"][arm] or
            manifest["inputs"] != expected or manifest["python"] != spec["python"] or
            len(set(manifest["cpus"])) != CORES or not manifest["job"]):
        raise ValueError("Wrong software, inputs or allocation")
    method = f"{arm}-{mode}"
    check_cli_settings(folder, dict(manifest, method=method, tools=runtime["tools"]), CORES)
    result = validate(folder, method)
    del result["stages_wall_s"]
    profile = read(folder/"profile.json")
    counts = read(folder/"metrics.json")["counts"]
    if (result["genes"] != genes or counts["genes"] != genes or counts["species"] != size
            or counts["species_pairs"] != size**2 or result["groups"] != counts["orthogroups"]):
        raise ValueError("Incomplete inference universe")
    for prefix in ("", "expansion."):
        native = profile["summed_worker_times"][prefix+"batch_viterbi_multipair_c"]
        if native["max_width"] != panel["widths"][arm]:
            raise ValueError("Unexpected native scoring width")
    return dict(result, counts=counts, expansion_scores=sum(r["count"] for r in profile["expansion"]))


def audit(folder, panel, runtimes, dataset, mode):
    paths = [folder/arm/"result" for arm in ARMS]
    left, right = [evidence(path, panel, runtimes[arm], dataset, mode, arm)
                   for arm, path in zip(ARMS, paths)]
    a, b = [read(path/"manifest.json") for path in paths]
    if a["job"] != b["job"] or a["cpus"] != b["cpus"]:
        raise ValueError("Mismatched allocations")
    differences = sorted(key for key in left.keys() | right.keys() if left.get(key) != right.get(key))
    try:
        checks = compare(*paths, require_raw=True, require_leiden=True)
    except ValueError as error:
        differences.append(str(error))
        checks = None
    return dict(job=a["job"], base=left, new=right, checks=checks, differences=differences)


def summarize(root, panel, runtimes):
    results = {}
    for dataset in PANELS:
        for mode in MODES:
            name = f"{dataset}-{mode}"
            folder = root/name
            try:
                result = audit(folder, panel, runtimes, dataset, mode)
                if read(folder/"comparison.json") != result:
                    raise ValueError("Changed comparison")
                results[name] = result
            except (OSError, KeyError, ValueError) as error:
                results[name] = dict(differences=[f"Unverified: {error}"])
    passed = all(not r["differences"] for r in results.values())
    print(json.dumps(dict(passed=passed, results=results), indent=2))
    if not passed:
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="action", required=True)
    for action in ("prepare", "run", "summarize"):
        p = modes.add_parser(action)
        p.add_argument("root", type=Path)
        p.add_argument("checksum")
        if action == "prepare":
            p.add_argument("timing", type=Path)
        elif action == "run":
            p.add_argument("dataset", choices=PANELS)
            p.add_argument("mode", choices=MODES)
    args = parser.parse_args()
    root = args.root.resolve()
    if args.action == "prepare":
        prepare(root, args.timing.resolve(), args.checksum)
        return
    panel, runtimes = checked(root, args.checksum)
    if args.action == "run":
        run(root, panel, runtimes, args.dataset, args.mode)
    else:
        summarize(root, panel, runtimes)


if __name__ == "__main__":
    main()
