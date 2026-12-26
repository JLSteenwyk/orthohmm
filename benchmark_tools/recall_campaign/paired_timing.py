"""Audit R179 against the prespecified matched-resource design, independently of fresh_cli."""
import argparse
import hashlib
import os

from common import BUILD, HERE, PHY, PIN, REC, SPEED, WORKING, digest, read, timed, write
from confirmation_design import FREEZE, check_build
from panel import rows
from report import table
from timed_results import fingerprint, record
from timing_controls import PANEL, panel
from timing_design import design


PLAN = "f55248b340ae4555c32fad35433f0788cdea9598164029b3d755b8cbbb802cbf"
RUNNER = "acfb8252d98db619b8d41b7980f5bbde1acb63af4174413b5f6dae8fbd4f2730"
SAME = ("partition","output","pairs","events","tree","scientific_files","genes","groups")
STAGES = ("family_recovery", "missing_taxon_search")


def plan():
    file = HERE/"R179_plan.tsv"
    planned = design()
    if digest(file) != PLAN or list(rows(file)) != [{k:str(v) for k,v in r.items()} for r in planned]:
        raise ValueError("Different timing plan")
    return planned


def audit_manifest(path, m, r, frozen, baseline, leiden):
    candidate = r["arm"] == "candidate"
    build = REC/frozen["build"] if candidate else BUILD
    sources = frozen["files"] if candidate else baseline["identity"]["builds"]["new"]
    code = baseline["identity"]["files"]
    method = "new-" + r["mode"]
    executable = baseline["spec"]["python"]
    expected = panel.command_for(method, path, executable, "mafft")
    env = m["environment"]
    if candidate:
        expected.append("--family_recovery")
    if (m["pilot"] or m["recovery"] != candidate or m["freeze_sha"] != r["freeze"]
            or m["mode"] != r["mode"] or m["method"] != method or m["dataset"] != r["dataset"]
            or m["host"].split(".")[0] != "bizon" or m["command"] != expected
            or m["inputs"] != baseline["inputs"][str(r["size"])]
            or m["code"] != sources or m["package"] != str(build/"orthohmm")
            or m["leiden"] != leiden or m["runner"] != RUNNER
            or m["monitor"] != digest(HERE.parent/"speed_campaign/panel_run.py")
            or set(m["tools"]) != set(leiden["tools"]) or executable not in m["tools"]
            or not m["tools"].items() <= code.items()
            or env["PATH"] != baseline["spec"]["path"]
            or env["PYTHONPATH"] != os.pathsep.join(dict.fromkeys([str(build),str(BUILD)]))
            or env["NUMBA_CACHE_DIR"] != str(path/"cache") or env["TMPDIR"] != str(path/"tmp")
            or any(env[k] != v for k,v in dict(PYTHONHASHSEED="0", CUDA_VISIBLE_DEVICES="",
                   OMP_NUM_THREADS="4", NUMBA_NUM_THREADS="4", OPENBLAS_NUM_THREADS="1",
                   MKL_NUM_THREADS="1", PYTHONNOUSERSITE="1", NUMPY_MADVISE_HUGEPAGE="0").items())):
        raise ValueError("Ineligible paired run: "+path.name)


def both(a,b):
    sha = digest(a)
    if sha != digest(b):
        raise ValueError("Upstream disagreement: "+str(a))
    return sha


def upstream(path, old, mode):
    data = {}
    for name in ("orthohmm_edges.txt", "phylogeny_candidate_superfamilies.txt",
                 "phylogeny_candidate_merges.json", "phylogeny_candidate_seeds.tsv"):
        if mode == "seq" and name.startswith("phylogeny"):
            continue
        data[name] = both(path/"out"/WORKING/name, old/"out"/WORKING/name)
    if mode == "phy":
        for folder, pattern in (("gene_trees","*.raw.nwk"), ("alignments","*.faa")):
            x = path/"out"/PHY/folder
            y = old/"out"/PHY/folder
            files = sorted(p.name for p in x.glob(pattern))
            if not files or files != sorted(p.name for p in y.glob(pattern)):
                raise ValueError("Different tree/alignment inventory")
            h = hashlib.sha256()
            for f in files:
                h.update(f.encode()+b"\0"+bytes.fromhex(both(x/f,y/f)))
            data[folder] = h.hexdigest()
    return data


def products(path, v, mode, recovery):
    check = v.copy()
    metrics = read(path/"metrics.json")
    if (bool(metrics["metadata"].get("family_recovery",False)) != recovery
            or any((k in metrics["stages"]) != recovery for k in STAGES)):
        raise ValueError("Unexpected stage or setting")
    if recovery and mode == "phy":
        if (check.pop("recovery") != read(path/"out"/PHY/"provenance_manifest.json")["family_recovery"]
                or check.pop("recovery_sha256") != digest(path/"out"/PHY/"orthohmm_recovery.tsv")):
            raise ValueError("Changed recovery evidence")
    return check, metrics


def audit_one(r, baseline, frozen, leiden):
    path = REC/"production"/r["run"]
    old = PANEL/f"b1-{r['size']:02d}-new-{r['mode']}"
    entry = record(path, pilot=False, freeze=FREEZE)
    m = read(path/"manifest.json")
    v = read(path/"validation.json")
    cost = read(path/"resources.json")
    audit_manifest(path, m, r, frozen, baseline, leiden)
    panel.recheck_resources(path, cost, m)
    check, metrics = products(path, v, m["mode"], m["recovery"])
    panel.recheck(path, m["method"], m["inputs"], check)
    panel.check_timing_settings(path, m)
    ref = read(old/"validation.json")
    if (not v["groups"] or cost["peak_anon_bytes"] <= 0 or cost["wall_s"] <= 0
            or entry["search_data"] != fingerprint(old)
            or v.get("tree") != ref.get("tree") or v["genes"] != ref["genes"]
            or (not m["recovery"] and any(v.get(k) != ref.get(k) for k in SAME))):
        raise ValueError("Unfrozen reference or output mismatch")
    sources = upstream(path, old, m["mode"])
    entry.update(block=r["block"], size=r["size"], position=r["position"], arm=r["arm"],
           launch_time=m["launch_time"], samples_sha256=cost["samples_sha256"],
           events=v.get("events","NA"), scientific_files=v["scientific_files"],
           evidence=v.get("recovery_sha256","NA"), edges=sources["orthohmm_edges.txt"],
           candidates=sources.get("phylogeny_candidate_superfamilies.txt","NA"),
           gene_trees=sources.get("gene_trees","NA"), alignments=sources.get("alignments","NA"),
           added_stage_wall_s=sum(v["stages_wall_s"].get(k,0.) for k in STAGES),
           added_stage_cpu_s=sum(metrics["stages"].get(k,{}).get(cpu,0.) for k in STAGES
                                 for cpu in ("user_cpu_s","system_cpu_s")))
    stages = [dict(run=path.name, job=m["job"], stage=name, seconds=val["wall_s"],
              cpu_s=val["user_cpu_s"]+val["system_cpu_s"], rss_bytes=val["peak_process_tree_rss_bytes"])
              for name,val in metrics["stages"].items()]
    return entry, stages


def consistency(entries):
    last = 0.
    seen, outputs, searches = set(), {}, {}
    for r in entries:
        if r["job"] in seen or float(r["launch_time"]) < last:
            raise ValueError("Overlap, repeated job or order differs from protocol")
        last = float(r["launch_time"]) + float(r["wall_s"])
        seen.add(r["job"])
        if searches.setdefault(r["size"],r["search_data"]) != r["search_data"]:
            raise ValueError("Search differs across methods or repeats")
        key = r["size"],r["mode"],r["arm"]
        signature = tuple(r[k] for k in ("partition","output","native","tree","events",
                                          "scientific_files","evidence","edges","gene_trees","alignments"))
        if outputs.setdefault(key,signature) != signature:
            raise ValueError("Biological or output disagreement across repeats")


def audit(block, dest, candidates_only):
    dest.mkdir()
    clock = {}
    check_build()
    previous = SPEED/"head35/verify36/transfer.json"
    if (digest(previous) != PIN["transfer_sha256"] or digest(PANEL/"freeze.json") != PIN["panel_sha256"]
            or digest(HERE/"fresh_cli.py") != RUNNER):
        raise ValueError("Changed freeze or runner")
    baseline, frozen, leiden = read(PANEL/"freeze.json"), read(HERE/"R138_frozen.json"), read(previous)["runtimes"]["new"]
    results, stages = [], []
    for r in plan():
        if r["block"] != block:
            continue
        if candidates_only and r["arm"] == "control":
            if not r["optional_control"] or (REC/"production"/r["run"]).exists():
                raise ValueError("Cannot omit required or attempted controls")
            continue
        with timed(clock, r["run"]):
            entry, times = audit_one(r,baseline,frozen,leiden)
            results.append(entry)
            stages.extend(times)
    consistency(results)
    table(dest/"records.tsv",results)
    table(dest/"stages.tsv",stages)
    write(dest/"verified.json",dict(dataset=block,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),plan=PLAN,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("block", choices=("A","B","C"))
    p.add_argument("dest")
    p.add_argument("--candidates-only",action="store_true")
    args = p.parse_args()
    audit(args.block,REC/"results"/args.dest,args.candidates_only)
