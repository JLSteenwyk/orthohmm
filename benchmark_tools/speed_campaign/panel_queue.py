"""Freeze and dispatch the sequential Threadripper timing panel. No implicit retries."""
import argparse
import ctypes
import fcntl
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

from panel_design import SIZES, read_runs, schedule, summarize
from panel_run import files_in, run, save
from profile_cli import digest, inputs
from panel_stability import baseline, differences


HERE = Path(__file__).resolve()
RESEARCH = HERE.parents[2]


def read(path):
    return json.loads(path.read_text())


def fingerprint(spec):
    scripts = [HERE.with_name(name + ".py") for name in
               ("panel_queue", "panel_design", "panel_run", "panel_check",
                "compare_profiles", "profile_cli", "panel_stability")]
    scripts.extend(RESEARCH/"benchmark_tools"/(name + ".py") for name in
                   ("audit_ob_orthofinder_provenance", "orthofinder_mcl_to_orthogroups",
                    "restore_orthofinder_ids", "audit_orthofinder_pair_tables",
                    "orthofinder_to_pairwise", "prepare_ob_candidate_neighborhood",
                    "summarize_matched_resources"))
    prefix = Path(spec["of"])
    package, = prefix.glob("lib/python*/site-packages/orthofinder")
    tools = [Path(spec["python"]), prefix/"bin/orthofinder",
             *(Path(shutil.which(name, path=spec["path"])) for name in ("mafft", "FastTree"))]
    if spec["famsa"]:
        tools.append(Path(spec["famsa"]))
    builds = {"of": files_in(package)}
    for key in ("base", "new"):
        package = Path(spec[key])/"orthohmm"
        builds[key] = files_in(package)
        for kernel in ("pair_align", "kmer_prefilter", "hmm_viterbi"):
            if f"search/csrc/{kernel}.so" not in builds[key]:
                raise ValueError(f"Missing native {kernel} in {package}")
    if not builds["of"] or builds["base"] == builds["new"]:
        raise ValueError("Expected distinct baseline and candidate, and installed OrthoFinder")
    if spec.get("head_to_head"):
        leiden = Path(spec["new"])/"leidenalg"
        builds["leiden"] = files_in(leiden)
        if len(list(leiden.glob("_c_leiden*.so"))) != 1:
            raise ValueError("Expected a local frozen native Leiden build")
    return dict(builds=builds, files={str(p): digest(p) for p in scripts + tools})


def prepare(args):
    spec = {key: str(getattr(args, key).resolve()) for key in ("archive", "base", "new", "of")}
    spec.update(path=os.environ["PATH"], python=sys.executable,
                gene_strategy=args.gene_strategy,
                famsa=str(args.famsa.resolve()) if args.famsa else None)
    sources = {str(n): inputs(args.archive, n)[1] for n in SIZES}
    if not sources["4"].items() < sources["8"].items() < sources["12"].items():
        raise ValueError("Non-nested inputs")
    references = {}
    if args.head_to_head:
        if not args.references or args.gene_strategy != "auto" or args.famsa:
            raise ValueError("The four-arm panel needs baseline outputs and MAFFT auto")
        spec.update(head_to_head=True, references=str(args.references.resolve()))
    identity = fingerprint(spec)
    if args.head_to_head:
        references = baseline(args.references, sources, identity["builds"]["base"])
    widths = {}
    for key in ("base", "new"):
        lib = ctypes.CDLL(str(Path(spec[key])/"orthohmm/search/csrc/hmm_viterbi.so"))
        widths[key] = lib.hmm_multipair_width() if hasattr(lib, "hmm_multipair_width") else (
            8 if lib.hmm_have_avx2() else 1)
        if widths[key] < 8:
            raise ValueError(f"Scalar build: {key}")
    args.root.mkdir()
    (args.root/"jobs").mkdir()
    save(args.root/"freeze.json", dict(spec=spec, identity=identity, inputs=sources, widths=widths,
                                      references=references))
    print(digest(args.root/"freeze.json"), widths)


def checked(root, checksum):
    path = root/"freeze.json"
    if digest(path) != checksum:
        raise ValueError("Panel freeze changed")
    freeze = read(path)
    if fingerprint(freeze["spec"]) != freeze["identity"]:
        raise ValueError("Frozen tools, build or research scripts changed")
    return freeze


def worker(root, index, checksum):
    # This process must be the allocation's only launcher at the first sample.
    freeze = checked(root, checksum)
    spec = freeze["spec"]
    row = schedule(6, spec.get("head_to_head", False))[index]
    method = row["method"]
    family = method.split("-")[0]
    args = argparse.Namespace(archive=Path(spec["archive"]), dest=root/row["directory"],
                              prefix=Path(spec[family]), method=method, size=row["size"],
                              famsa=Path(spec["famsa"]) if spec["famsa"] else None,
                              gene_strategy=spec["gene_strategy"] if method == "new-phy" else "auto",
                              diagnostic=False, frozen_leiden=freeze["identity"]["builds"].get("leiden"))
    if inputs(args.archive, args.size)[1] != freeze["inputs"][str(args.size)]:
        raise ValueError("Frozen inputs changed")
    os.environ["PATH"] = spec["path"]
    with (root/".timing.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args)
        if read(args.dest/"manifest.json")["code"] != freeze["identity"]["builds"][family]:
            raise ValueError("Measured different software")
        if spec.get("head_to_head") and family == "new":
            drift = differences(freeze["references"], row, args.dest)
            save(args.dest/"stability.json", dict(differences=drift))
            print("Differences from baseline:", drift, flush=True)


def command(root, python, checksum, index, after):
    launch = ["exec", "env", f"PYTHONPATH={RESEARCH}", python, str(HERE), "worker",
              str(root), str(index), checksum]
    cmd = ["sbatch", "--parsable", "--no-requeue", "--nodes=1", "--nodelist=bizon",
           "--ntasks=1", "--cpus-per-task=32", "--hint=nomultithread", "--mem=128G",
           "--time=1-00:00:00", f"--job-name=oh-panel-{index:03d}", f"--chdir={root}",
           f"--output={root}/jobs/%j.log", "--kill-on-invalid-dep=yes"]
    if after:
        cmd.append(f"--dependency=afterok:{after}")
    return cmd + ["--wrap", shlex.join(launch)]


def terminal(jobs):
    if not jobs:
        return {}
    output = subprocess.check_output(["sacct", "-nX", "-P", "-j", ",".join(jobs),
                                      "-o", "JobIDRaw,State%40,ExitCode"], text=True)
    results = {}
    for line in output.splitlines():
        job, state, code = line.split("|")
        state = state.split()[0]
        if job in results or state not in ("COMPLETED", "FAILED", "CANCELLED", "TIMEOUT",
                                            "OUT_OF_MEMORY", "NODE_FAIL", "PREEMPTED"):
            raise ValueError(f"Not safely terminal: {line}")
        results[job] = state == "COMPLETED" and code == "0:0"
    if set(results) != set(jobs):
        raise ValueError("Missing Slurm record; reconcile before submitting")
    return results


def resume(root, checksum, retry):
    receipts = sorted((root/"jobs").glob("*.json"))
    if (root/"jobs"/"submitting").exists():
        raise ValueError("Unconfirmed submission: reconcile with Slurm first")
    attempts = [read(path) for path in receipts]
    ids = [entry["job"] for entry in attempts]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate submitted job")
    ok = terminal(ids)
    plan = schedule(6, read(root/"freeze.json")["spec"].get("head_to_head", False))
    completed, failed = 0, None
    for entry in attempts:
        job, index = entry["job"], entry["index"]
        if entry["freeze"] != checksum or index < completed:
            raise ValueError("Changed freeze or repeated eligible row")
        if index > completed:
            # Failed predecessor: Slurm cancels its pending descendants.
            if not failed or ok[job]:
                raise ValueError("Out-of-order job")
            continue
        if ok[job]:
            folder = root/plan[index]["directory"]
            if read(folder/"manifest.json")["job"] != job or not (folder/"validation.json").is_file():
                raise ValueError(f"Missing or mismatched completed output: {job}")
            completed += 1
            failed = None
        else:
            failed = job
    if failed != retry:
        raise ValueError(f"Retry requires the first failed job ID: {failed}")
    for index in range(completed, len(plan)):
        folder = root/plan[index]["directory"]
        if not folder.exists():
            continue
        if (index != completed or not failed or (folder/"validation.json").exists()
                or ((folder/"manifest.json").exists() and read(folder/"manifest.json")["job"] != failed)):
            raise ValueError(f"Unexpected or already validated output: {folder}")
    return completed, len(attempts)


def dispatch(args):
    root = args.root
    with (root/".submit.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        ledger = root/"jobs"
        checksum = digest(root/"freeze.json")
        spec = checked(root, checksum)["spec"]
        start, count = resume(root, checksum, args.retry)
        head = spec.get("head_to_head", False)
        plan = schedule(args.blocks, head)
        if args.blocks == 6:
            initial = summarize(read_runs(Path(spec["archive"]), root, 3), head)
            if not any(c["need_three_more"] for s in initial.values() for c in s["contrasts"].values()):
                raise ValueError("Extension not indicated")
        if start >= len(plan):
            print("All requested jobs accounted for. Run panel_design.py --summarize.")
            return
        after = None
        for i in range(start, min(len(plan), start + args.limit)):
            cmd = command(root, spec["python"], checksum, i, after)
            if not args.submit:
                print(plan[i]["directory"], shlex.join(cmd))
                after = f"job-{i}"
                continue
            if i == start and args.retry:
                folder = root/plan[i]["directory"]
                if folder.exists():
                    folder.rename(ledger/("failed-"+args.retry))
            entry = dict(index=i, freeze=checksum, command=cmd)
            # An interrupted sbatch can have created a live job. Never
            # automatically replay a submission with unknown disposition.
            pending = ledger/"submitting"
            save(pending, entry)
            output = subprocess.check_output(cmd, text=True)
            job = output.strip().split(";")[0]
            if not job.isdecimal():
                raise ValueError(f"Unexpected sbatch response: {output}")
            save(ledger/f"{count:05d}.json", dict(**entry, job=job))
            pending.unlink()
            print(i, plan[i]["directory"], job, flush=True)
            after = job
            count += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    for name in ("prepare", "dispatch", "worker"):
        p = modes.add_parser(name)
        p.add_argument("root", type=Path)
        if name == "prepare":
            for key in ("archive", "base", "new", "of"):
                p.add_argument(key, type=Path)
            p.add_argument("--head-to-head", action="store_true")
            p.add_argument("--references", type=Path)
            alignment = p.add_mutually_exclusive_group()
            alignment.add_argument("--famsa", type=Path)
            alignment.add_argument("--gene-strategy", choices=("auto", "retree2"), default="auto")
        elif name == "dispatch":
            p.add_argument("--blocks", type=int, choices=(3, 6), default=3)
            p.add_argument("--submit", action="store_true")
            p.add_argument("--limit", type=int, default=108)
            p.add_argument("--retry")
        else:
            p.add_argument("index", type=int, choices=range(108))
            p.add_argument("checksum")
    args = parser.parse_args()
    args.root = args.root.resolve()
    if args.mode == "prepare":
        prepare(args)
    elif args.mode == "dispatch":
        dispatch(args)
    else:
        worker(args.root, args.index, args.checksum)


if __name__ == "__main__":
    main()
