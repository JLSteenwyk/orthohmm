"""R792. Fixed refinement ablation in research workers. No labels or tuning."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
from unittest.mock import patch

from common import BUILD, HERE, REC, SPEED, WORKING, digest, read, task_cpus, verify, write
from stock_worker import SavedHits
import standalone_check as std


LOCK = "ea85eecf4d59e3daeadb4e9a7cf64fade7b693db2da9c9216b22240cff6376a0"
BASE = REC / "results"
ORDER = ("control_seq", "recovery_seq", "control_phy", "recovery_phy")
CLUSTERS = "orthohmm_edges_clustered.txt"
CANDIDATES = "phylogeny_candidate_superfamilies.txt"
SIDE = (CANDIDATES, "phylogeny_candidate_seeds.tsv", "phylogeny_candidate_merges.json")
NO_MARKERS = ("orthohmm.phylogeny.PhylogenyConfigurationError: Cannot infer a species tree: "
              "no multi-species single-copy candidate families passed the occupancy filter.")


def identity(arm):
    if arm == "control":
        return BUILD, read(SPEED / "head35/panel/freeze.json")["identity"]["builds"]["new"]
    if arm != "recovery":
        raise ValueError("Unknown arm")
    frozen = read(HERE / "R138_frozen.json")
    return REC / frozen["build"], frozen["files"]


def flags(policy):
    if policy == "observed":
        return {}
    if policy == "no_large":
        return {"copy_split_min_size": 0}
    raise ValueError("Unplanned perturbation")


def worker():
    import leidenalg._c_leiden as backend
    from orthohmm import orthohmm as app
    from orthohmm.search import engine

    plan = read("replay.json")
    build, files = identity(plan["arm"])
    if (Path(app.__file__).parent != build / "orthohmm"
            or any(digest(build / "orthohmm" / k) != v for k, v in files.items())
            or digest(backend.__file__) != read(SPEED / "head35/verify36/transfer.json")["runtimes"]["new"]["sha256"]):
        raise ValueError("Changed inference build")
    saved = SavedHits(Path(plan["source"]))
    if (len(set(saved.sp)) not in (50, 51) or len(set(saved.sp)) != plan["taxa"]
            or app.DEFAULT_COPY_SPLIT_MIN_DATASET_SPECIES != 50):
        raise ValueError("Not the broad branch")
    original = app._refine_cluster_file
    clusters = Path("out") / WORKING / CLUSTERS
    state = {}

    def refine(*args, **kwargs):
        if state or "copy_split_min_size" in kwargs:
            raise ValueError("Unexpected configuration")
        state["pre"] = digest(clusters)
        ret = original(*args, **kwargs, **flags(plan["policy"]))
        state["refined"] = digest(clusters)
        return ret

    if any(Path("out").iterdir()):
        raise ValueError("Not a fresh output directory")
    with patch.object(engine, "execute_builtin_search", saved.load), \
         patch.object(app, "_collect_search_hit_arrays", saved.collect), \
         patch.object(app, "_refine_cluster_file", refine):
        sys.argv = ["orthohmm", *plan["args"]]
        print("R792 RESEARCH CHECKPOINT ABLATION ONLY", flush=True)
        try:
            app.main()
        except SystemExit as exc:
            if exc.code not in (None, 0):
                raise
    if (saved.calls, saved.collections, len(state)) != (1, 1, 2):
        raise ValueError("Incomplete pipeline")
    write("stages.json", state)


def settings(tokens):
    result = {}
    args = iter(tokens)
    for key in args:
        value = True if key == "--family_recovery" else next(args, None)
        if key in result or not key.startswith("--") or value is None:
            raise ValueError("Ambiguous configuration")
        result[key] = value
    return result


def plan_for(source, dest, arm, mode, policy, n):
    flags(policy)
    build, _ = identity(arm)
    original = read(source / "command.json")
    if Path(original["build"]) != build or len(original["inputs"]) != n:
        raise ValueError("Different program or taxa")
    inputs = {Path(f).name: sha for f, sha in original["inputs"].items()}
    sha = std.inputs(source / "input", inputs)
    cmd = std.command(source / "input", dest, 4, mode, arm)
    args = cmd[3:]
    expected = std.command(source / "input", source, 4, mode, arm)
    if (original["cmd"][1:8] != expected[1:8]
            or settings(original["cmd"][8:]) != settings(expected[8:])):
        raise ValueError("Unmatched CLI settings")
    return dict(source=str(source), taxa=n, mode=mode, arm=arm, policy=policy,
                input_sha=sha, build=str(build), args=args, scope="primary_checkpoint_only")


def collect(folder, original, ref, before, plan):
    mode, arm = plan["mode"], plan["arm"]
    audit = read(folder / "stages.json")
    counts = read(folder / "metrics.json")["counts"]
    out = folder / "out"
    proof = std.products(out, mode, arm)
    if (audit["pre"] != before or audit["refined"] != digest(ref / "refined.txt")
            or any(proof[k] != original[k] for k in ("search", "edges"))):
        raise ValueError("Different input, graph or refinement")
    if plan["policy"] == "observed" and proof != original:
        raise ValueError("Intact replay differs from R704")
    if mode == "phy":
        if (any(digest(ref / WORKING / f) != digest(out / WORKING / f) for f in SIDE)
                or any(counts[k] for k in ("phylogeny_checkpoint_hits", "phylogeny_remapped_checkpoint_hits",
                                          "phylogeny_species_tree_checkpoint_hit"))):
            raise ValueError("Different candidate families or cached phylogeny")
    return dict(**proof, **audit, args_sha=digest(folder / "replay.json"), metrics=digest(folder / "metrics.json"))


def one(source, dest, ref, before, arm, mode, policy, n):
    original = std.products(source / "out", mode, arm)
    plan = plan_for(source, dest, arm, mode, policy, n)
    dest.mkdir(parents=True)
    (dest / "out").mkdir()
    write(dest / "replay.json", plan)
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(dict.fromkeys([plan["build"], str(BUILD)])),
           "NUMBA_NUM_THREADS": "4", "OMP_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "1",
           "MKL_NUM_THREADS": "1", "PYTHONFAULTHANDLER": "1"}
    with (dest / "native.log").open("x") as log:
        cmd = ["/usr/bin/time", "-f", "%e %U %S %M", "-o", str(dest / "elapsed.txt"),
               sys.executable, "-B", str(Path(__file__).resolve()), "--worker"]
        result = subprocess.run(cmd, cwd=dest, env=env, stdout=log, stderr=subprocess.STDOUT)
    wall, user, kernel, memory = map(float, (dest / "elapsed.txt").read_text().splitlines()[-1].split())
    status = "complete"
    proof = {}
    if result.returncode:
        msg = (dest / "native.log").read_text()
        if (policy == "observed" or mode != "phy" or result.returncode != 1
                or [line for line in msg.splitlines() if "Error:" in line] != [NO_MARKERS]):
            raise RuntimeError((dest, msg[-1200:]))
        status = "no_eligible_markers"
    else:
        proof = collect(dest, original, ref, before, plan)
    write(dest / "status.json", dict(returncode=result.returncode, status=status, proof=proof))
    return dict(wall_s=wall, cpu_s=user+kernel, max_process_kib=memory, status=status,
                status_sha=digest(dest / "status.json"), log=digest(dest / "native.log"),
                input_sha=plan["input_sha"], **proof)


def schedule(i):
    if not 0 <= i < 8:
        raise ValueError("Invalid history")
    if i == 0:
        for key in ORDER:
            yield 50, "observed", key
    for n in (50, 51):
        for key in ORDER:
            yield n, "no_large", key


def fingerprint():
    import hashlib
    keys = ("COPY_DOWNSTREAM.md", "copy_native.py", "branch_replay.py", "stock_worker.py",
            "standalone_check.py", "BEST_CONFIG.json", "R138_frozen.json", "R704_jobs.tsv",
            "R786_jobs.tsv", "R786_bindings.tsv")
    if digest(HERE / keys[0]) != LOCK:
        raise ValueError("Changed protocol")
    return hashlib.sha256("".join(digest(HERE/k) for k in keys).encode()).hexdigest()


def run(name, stamp):
    import branch_replay as base
    from branch_rescue import checked
    from report import table
    from validation_register import records

    pins = verify()
    tag = name.split("-")[1]
    i = int(tag[1:])
    if (task_cpus() != 4 or tag != f"p{i}" or name.split("-")[0] not in ("R792", "R792b", "R792c")
            or not 0 <= i < 8 or stamp != fingerprint()):
        raise ValueError("Unexpected run request")
    seed = base.data.panel.SEEDS[i]
    previous, receipt = checked("R704", tag)
    reference, _ = checked("R786", "all")
    dest = BASE / name
    dest.mkdir()
    rows = []
    for n, policy, key in schedule(i):
        if shutil.disk_usage(dest).free < 200 * 2**30:
            raise ValueError("Storage reserve reached")
        case = f"dense{n}_{seed}"
        arm, mode = key.split("_")
        _, links = base.source(tag, seed, n, receipt)
        row, = records("R786_bindings", seed=str(seed), taxa=str(n))
        if links["orthohmm_edges.txt"] != row["graph"]:
            raise ValueError("Different source graph")
        trial = dict(seed=seed, taxa=n, policy=policy, mode=mode, arm=arm)
        print(trial, flush=True)
        r = one(previous/case/key, dest/case/policy/key, reference/case/policy, row["pre"],
                arm, mode, policy, n)
        print(r["status"], r["wall_s"], flush=True)
        rows.append(dict(**trial, **r))
    if fingerprint() != stamp or pins != verify():
        raise ValueError("Files changed during run")
    table(dest / "attempts.tsv", rows)
    write(dest / "verified.json", dict(dataset=tag, job=os.environ["SLURM_JOB_ID"], pins=pins, stamp=stamp,
          source=digest(previous/"verified.json"), ref=digest(reference/"verified.json"),
          files={"attempts.tsv":digest(dest/"attempts.tsv")}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", action="store_true")
    parser.add_argument("name", nargs="?")
    parser.add_argument("stamp", nargs="?")
    args = parser.parse_args()
    if args.worker and not args.name and not args.stamp:
        worker()
    elif not args.worker and args.name and args.stamp:
        run(args.name, args.stamp)
    else:
        parser.error("supply a name and stamp or --worker only")


if __name__ == "__main__":
    main()
