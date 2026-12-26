"""R540-542: verify the packaged CPU implementation against the eight R138 runs.

The package includes later accounting and exact optimizations. The fresh single
runs are software cross-checks only. They are not pooled with timing replicates.
"""
import argparse
import hashlib
import json
import os
from string import ascii_uppercase

from common import HERE, REC, SPEED, PIN, digest, read, write
from confirmation_design import FREEZE, check_build
from confirmation_ledger import PANEL as ROSTER, validate_files, verify_stages
from fresh_cli import panel_input
from paired_timing import RUNNER, audit_manifest, panel, products, upstream
from panel import rows
from report import table
from sim_cli import identity
from singleton_check import counts
from timed_results import record
from timing_controls import PANEL

LEDGER = "fd1037f86dfcbec424ab548a64c6b0f73fbac6c955181c22eaaa331e8ddecb28"
ORDER = ("ob", "qfo", "three", "ygob")
CHANGES = {"search/msa_profile.py", "helpers.py", "search/secondary.py",
           "phylogeny.py", "phylogeny_pipeline.py"}


def roster():
    if digest(HERE/"R222_ledger.tsv") != LEDGER:
        raise ValueError("Original scientific ledger changed")
    prior = list(rows(HERE/"R222_ledger.tsv"))
    refs = {(r["dataset"], r["mode"]): r for r in prior}
    if (len(prior) != 8 or len(refs) != 8 or
            {r["experiment"]:(r["dataset"], r["mode"], int(r["cpus"])) for r in prior} != ROSTER or
            any(r["freeze"] != FREEZE for r in prior)):
        raise ValueError("Incomplete or duplicate control")
    return refs


def verify_package(build):
    previous = read(HERE/"R138_frozen.json")
    if (build["status"] != "frozen" or build["dirty"] or
            build["files"] != identity(REC/build["build"]) or
            build["leiden"] != previous["leiden"] or
            build["script"] != digest(HERE/"build_receipt.py") or
            build["driver"] != digest(HERE/"sim_cli.py")):
        raise ValueError("Package changed")
    for key, prefix in [("sources", "orthohmm/"), ("files", "")]:
        b, a = build[key], previous[key]
        delta = {k for k in b.keys() | a.keys() if b.get(k) != a.get(k)}
        if key == "files":
            delta.discard("search/csrc/hmm_viterbi_cuda.so")  # Unused on CPU.
        if delta != {prefix+x for x in CHANGES}:
            raise ValueError(f"Unexpected {key} changes: {delta}")
        if any(build["files"][x] != build["sources"]["orthohmm/"+x] for x in CHANGES):
            raise ValueError("Packaged Python does not match sources")


def design(receipt):
    check_build()
    build = read(REC/receipt)
    verify_package(build)
    refs = roster()
    freeze = digest(REC/receipt)
    names = [(d, m) for d in ORDER for m in ("seq", "phy")]
    for i, (dataset, mode) in enumerate(names):
        ref = refs[dataset,mode]
        run = "R541"+ascii_uppercase[i]+"-"+dataset+"-"+mode
        yield dict(run=run, dataset=dataset, mode=mode, arm="candidate", control=ref["experiment"],
                   prior=ref["execution"], receipt=receipt, freeze=freeze, app=build["app"],
                   cpus=32, memory_gib=128, runner=RUNNER, scope="implementation_only")


def lock(receipt):
    plan = list(design(receipt))
    if any((REC/"production"/r["run"]).exists() for r in plan):
        raise ValueError("Cannot freeze after implementation checks")
    with (HERE/"R540_frozen.json").open("xb") as out:
        out.write((REC/receipt).read_bytes())
    table(HERE/"R540_plan.tsv", plan)
    print("release", plan[0]["freeze"], "plan", digest(HERE/"R540_plan.tsv"))


def compare(new, prior, summary, actual):
    differences = {k for k in new.keys() | prior.keys()
                   if k != "stages_wall_s" and (k not in new or k not in prior or new[k] != prior[k])}
    if differences:
        raise ValueError(f"Scientific products differ: {sorted(differences)}")
    if set(new["stages_wall_s"]) != set(prior["stages_wall_s"]):
        raise ValueError("Different stage inventory")
    for k in ("genes", "orthogroups", "singletons"):
        if actual[k] != int(summary[k]):
            raise ValueError("Different membership count: "+k)
    for key in ("partition", "output", "tree", "events", "pairs"):
        if new.get(key, "NA") != summary[key]:
            raise ValueError("Mismatch with R222: "+key)
    if new.get("recovery_sha256", "NA") != summary["recovery"]:
        raise ValueError("Recovery evidence differs")

def verify_run(r, build, ref):
    d, mode = r["dataset"], r["mode"]
    path = REC/"production"/r["run"]
    old = REC/("production" if ref["scope"] == "matched" else "confirmation")/f"{r['control']}-{d}-{mode}"
    prior = validate_files(old)
    if digest(old/"verified.json") != r["prior"] or prior["job"] != ref["job"]:
        raise ValueError("Unexpected prior execution")
    row = record(path, pilot=False, freeze=r["freeze"])
    m = read(path/"manifest.json")
    v = read(path/"validation.json")
    c = read(path/"resources.json")
    baseline = read(PANEL/"freeze.json")
    _, inputs = panel_input(d, mode)
    if hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest() != ref["input_sha"]:
        raise ValueError("Proteome digest differs from R222")
    # Reuse the R179 software and CPU checks with the corresponding full input set.
    baseline["inputs"] = {"full": inputs}
    leiden = read(SPEED/"head35/verify36/transfer.json")["runtimes"]["new"]
    audit_manifest(path, m, dict(r, size="full"), build, baseline, leiden)
    panel.recheck_resources(path, c, m)
    core, metrics = products(path, v, mode, True)
    panel.recheck(path, m["method"], inputs, core)
    panel.check_timing_settings(path, m)
    actual = counts(path)
    compare(v, read(old/"validation.json"), ref, actual)
    if any(actual[k] != metrics["counts"][k] for k in actual):
        raise ValueError("Incorrect CLI membership counters")
    src = upstream(path, old, mode)
    if row["search_data"] != ref["search"] or src["orthohmm_edges.txt"] != ref["edges"]:
        raise ValueError("Unexpected search or graph")
    row.update(control=r["control"], prior_job=ref["job"], prior=r["prior"],
               prior_cpus=ref["cpus"], app=r["app"], scope=r["scope"], launch_time=m["launch_time"],
               singletons=actual["singletons"], file_count=v["file_count"],
               scientific_files=v["scientific_files"], evidence=v.get("recovery_sha256", "NA"),
               edges=ref["edges"], alignments=src.get("alignments", "NA"),
               trees=src.get("gene_trees", "NA"), events=v.get("events", "NA"))
    stages = [dict(run=r["run"], job=row["job"], **v) for v in verify_stages(metrics, core)]
    return row, stages


def verify_dataset(dataset, plan_sha, dest):
    if (digest(HERE/"R540_plan.tsv") != plan_sha or digest(HERE/"fresh_cli.py") != RUNNER or
            digest(PANEL/"freeze.json") != PIN["panel_sha256"] or
            digest(SPEED/"head35/verify36/transfer.json") != PIN["transfer_sha256"]):
        raise ValueError("Altered protocol")
    plan = list(rows(HERE/"R540_plan.tsv"))
    build = read(HERE/"R540_frozen.json")
    expected = [{k:str(v) for k,v in t.items()} for t in design(plan[0]["receipt"])]
    if plan != expected or digest(HERE/"R540_frozen.json") != plan[0]["freeze"]:
        raise ValueError("Conflicting release freeze")
    dest.mkdir()
    refs = roster()
    records, stages = [], []
    for r in plan:
        if r["dataset"] == dataset:
            info, times = verify_run(r, build, refs[dataset,r["mode"]])
            print(info["run"], "verified", info["file_count"], flush=True)
            records.append(info)
            stages.extend(times)
    if (len(records) != 2 or records[0]["job"] == records[1]["job"] or
            any(records[0][k] != records[1][k] for k in ("genes","search_data","edges"))):
        raise ValueError("Missing or contradictory records")
    table(dest/"records.tsv", records)
    table(dest/"stages.tsv", stages)
    write(dest/"verified.json", dict(dataset=dataset, job=os.environ["SLURM_JOB_ID"],
          plan=plan_sha, code=digest(__file__), files={p.name:digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("lock").add_argument("receipt")
    sub = commands.add_parser("check")
    sub.add_argument("dataset", choices=ORDER)
    sub.add_argument("dest")
    sub.add_argument("plan_sha")
    args = parser.parse_args()
    if args.command == "lock":
        lock(args.receipt)
    else:
        verify_dataset(args.dataset, args.plan_sha, REC/"results"/args.dest)
