"""Trace exact Seq changes in paired development runs, not a timing trial."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import subprocess
import sys

from compare_profiles import compare, read
from panel_check import oh_check
from simulation_screen import SEQUENCE_METHOD, cases, digest, pin_cores, prepare, save, score

DRIVER = Path(__file__).with_name("profile_cli.py").resolve()


def source_code(prefix):
    package = prefix.resolve()/"orthohmm"
    code = {str(p.relative_to(package)): digest(p) for p in package.rglob("*")
            if p.suffix in (".py", ".so")}
    for kernel in ("hmm_viterbi", "kmer_prefilter", "pair_align"):
        if "search/csrc/"+kernel+".so" not in code:
            raise ValueError("Missing CPU kernel: "+kernel)
    return dict(package=str(package), code=code)


def launch(archive, prefix, run, records, *, mode="seq", path=None, gene_strategy="auto"):
    source, = {Path(r["absolute_path"]).parent for r in records}
    cmd = [sys.executable, str(DRIVER), str(archive), str(run), str(len(records)),
           mode, "--cores", "4", "--prepared-input", str(source)]
    if gene_strategy != "auto":
        cmd.extend(["--gene-strategy", gene_strategy])
    env = dict(os.environ, PYTHONPATH=str(prefix), CUDA_VISIBLE_DEVICES="", PYTHONHASHSEED="0",
               MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="4",
               NUMBA_NUM_THREADS="4", NUMPY_MADVISE_HUGEPAGE="0")
    if path is not None:
        env.update(PATH=path, PYTHONNOUSERSITE="1")
    with run.with_suffix(".log").open("x") as log:
        return subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT,
                              check=mode == "seq").returncode


def check_run(run, build, prepared):
    _, truth, records, owners, species = prepared
    manifest = read(run/"manifest.json")
    expected = {Path(r["absolute_path"]).name: r["sha256"] for r in records}
    if (manifest["inputs"] != expected or set(p.name for p in (run/"input").iterdir()) != set(expected)
            or any(manifest[k] != v for k, v in build.items())):
        raise ValueError("Wrong input or build")
    flags = manifest["flags"]
    if (len(set(manifest["cpus"])) != 4 or flags[flags.index("-c")+1] != "4"
            or flags[flags.index("--search_result_order")+1] != "canonical"
            or "--phylogeny" in flags):
        raise ValueError("Wrong Seq settings")
    checks = oh_check(run, False, set(owners))
    del checks["stages_wall_s"]
    return dict(checks=checks, score=score(run/"out", truth, owners, species, SEQUENCE_METHOD))


def check_case(archive, row, prepared, runs, builds):
    name, truth, _, owners, species = prepared
    old = archive/"benchmarks/results/publication_variable_native_methods_v3"/name/SEQUENCE_METHOD
    artifact, = row["prediction_artifacts"]
    if (row["status"] != "complete" or digest(old/"orthohmm_orthogroups.txt") != artifact["sha256"]
            or score(old, truth, owners, species, SEQUENCE_METHOD) != row["score"]):
        raise ValueError("Historical Seq score not reproduced")
    parity = compare(runs["original"], runs["candidate"], require_raw=True)
    a, b = [check_run(runs[k], builds[k], prepared) for k in ("original", "candidate")]
    if a != b:
        raise ValueError("Unexpected Seq regression")
    return dict(name=name, condition=row["condition"], seed=row["seed"],
                truth=row["truth_sha256"], historical=row["score"], parity=parity, **a)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "baseline", "candidate", "dest"):
        p.add_argument(key, type=Path)
    p.add_argument("--indices", nargs="+", type=int)
    p.add_argument("--read", action="store_true", help="Recompute recorded checks without new inference")
    args = p.parse_args()
    archive = args.archive.resolve()
    dest = args.dest.resolve()
    rows = cases(archive, SEQUENCE_METHOD)
    indices = args.indices or list(range(len(rows)))
    if len(set(indices)) != len(indices) or not set(indices) <= set(range(len(rows))):
        raise ValueError("Invalid development indices")
    prefixes = dict(original=args.baseline.resolve(), candidate=args.candidate.resolve())
    builds = {k: source_code(v) for k,v in prefixes.items()}
    if builds["original"]["code"] == builds["candidate"]["code"]:
        raise ValueError("Expected distinct builds")
    meta = dict(indices=indices, builds=builds, driver=digest(DRIVER))
    if args.read:
        if meta != read(dest/"manifest.json"):
            raise ValueError("Panel or build changed")
    else:
        pin_cores(4)
        dest.mkdir()
        save(dest/"manifest.json", meta)
    counts = Counter()
    for i in indices:
        row = rows[i]
        prepared = prepare(archive, row)
        folder = dest/prepared[0]
        runs = {arm: folder/arm for arm in prefixes}
        if not args.read:
            folder.mkdir()
            for arm in (list(prefixes)[::-1] if i%2 else prefixes):
                launch(archive, prefixes[arm], runs[arm], prepared[2])
        detail = check_case(archive, row, prepared, runs, builds)
        receipt = folder/"checked.json"
        if args.read:
            if detail != read(receipt):
                raise ValueError("Recorded comparison changed: "+prepared[0])
        else:
            save(receipt, detail)
            print(i, prepared[0], "matched", flush=True)
        counts.update({k: v for k,v in detail["parity"].items() if type(v) is int})
        counts["cases"] += 1
        counts["historical_score_changes"] += detail["historical"] != detail["score"]
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
