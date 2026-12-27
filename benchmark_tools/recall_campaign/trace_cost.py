"""R711: read back full-size CLI timers and the archived diagnostic worker traces."""
import json
from itertools import product
import os

from benchmark_tools.speed_campaign import profile_cli
from common import HERE, REC, SPEED, DATASETS, PIN, digest, read, timed, write, task_cpus
from report import table
import specimen_export as specimens


CORE = ("search","edge_thresholds","network_edges","clustering","profile_expansion",
        "refinement","orthogroup_materialization")
ADDED = ("missing_taxon_search","family_recovery")
PHY = ("phylogeny_candidates","phylogeny")
WORK = ("species","genes","species_pairs","search_candidates","significant_hits",
        "high_sensitivity_rbnh_edges","high_sensitivity_singleton_edges","high_sensitivity_profiles",
        "high_sensitivity_profile_candidates","high_sensitivity_profile_hits","high_sensitivity_profile_edges",
        "high_sensitivity_final_singleton_edges","network_edges")
PASS = ("initial","multipass","profile","pre_refine")


def stages(blob,mode,arm):
    expected = CORE + (ADDED if arm=="recovery" else ()) + (PHY if mode=="phy" else ())
    if (blob["status"]!="complete" or set(blob["stages"])!=set(expected)
            or bool(blob["metadata"].get("family_recovery"))!=(arm=="recovery")):
        raise ValueError("Unexpected stage census")
    wall = blob["wall_s"]
    cpu = blob["user_cpu_s"]+blob["system_cpu_s"]
    if min(wall,cpu)<=0:
        raise ValueError("Invalid timer")
    output = []
    for name,stage in blob["stages"].items():
        w,c = stage["wall_s"],stage["user_cpu_s"]+stage["system_cpu_s"]
        peak = stage["peak_process_tree_rss_bytes"]
        if w<0 or c<0 or peak<0 or peak>blob["peak_process_tree_rss_bytes"]:
            raise ValueError("Unexpected timer")
        output.append(dict(stage=name,wall_s=w,cpu_s=c,peak_tree_rss=peak,
                           wall_fraction=w/wall,cpu_fraction=c/cpu))
    for m in ("wall_fraction","cpu_fraction"):
        if sum(r[m] for r in output)>1.0001:
            raise ValueError("Overlapping whole stages")
    return output


def worker(folder,meta,target,sizes):
    saved = read(folder/"profile.json")
    trace = folder/"trace"
    new = profile_cli.summarize(trace,sizes["species"])
    prior = read(folder.parent.parent/"comparison.json")
    stats = prior["checks"]
    if (saved!=new or prior["differences"] or prior["job"]!=target["job_number"] or
        prior["new"]["scientific_files"]!=target["scientific_files"] or
        not stats["raw_checked"] or not stats["expansion_checked"] or
        stats["comparisons"]!=sizes["species_pairs"] or
        stats["candidates"]!=sizes["search_candidates"] or stats["hits"]!=sizes["significant_hits"] or
        sum(r["count"] for r in saved["comparisons"])!=stats["candidates"] or
        sum(r["kept"] for r in saved["comparisons"])!=stats["hits"]):
        raise ValueError("Mismatched raw trace")
    times = saved["summed_worker_times"]
    if (times["batch_viterbi_multipair_c"]["scored_pairs"]!=stats["candidates"] or
        times["expansion.batch_viterbi_multipair_c"]["scored_pairs"]!=prior["new"]["expansion_scores"] or
        saved["expansion"][0]["count"]!=sizes["high_sensitivity_profile_candidates"]):
        raise ValueError("Raw and profile score counts differ")
    if target["mode"]=="phy":
        if any(times[k]["calls"]!=sizes["phylogeny_reconciled_families"]
               for k in ("alignment","gene-tree inference","reconcile_gene_tree")):
            raise ValueError("Incomplete timing for a gene family")
    graphs = []
    for path in sorted(trace.glob("*.jsonl")):
        with path.open() as f:
            for line in f:
                if '"graph":' not in line:
                    continue
                state = json.loads(line)
                g = state["graph"]
                if (state["stage"]!="execute_leiden" or state["seed"]!=4 or state["resolution"]!=.1 or
                        not state["isolates"] or g["genes"]!=sizes["genes"]):
                    raise ValueError("Unexpected clustering")
                graphs.append(dict(**meta,stage=PASS[len(graphs)],edges=g["edges"],groups=g["clusters"],
                              weights=g["columns"]["weights"][1],wall_s=state["seconds"]))
    if (len(graphs)!=4 or graphs[0]["edges"]!=sizes["high_sensitivity_rbnh_edges"] or
            graphs[3]["edges"]!=sizes["network_edges"]):
        raise ValueError("Incomplete Leiden passes")
    raw = [dict(**meta,step=k,calls=v["calls"],summed_elapsed_s=v["seconds"],
                process_cpu_s=v.get("cpu"),scored=v.get("scored_pairs"),max_width=v.get("max_width"))
            for k,v in sorted(times.items())]
    return raw,graphs


def run():
    if task_cpus()!=1:
        raise ValueError("Require one CPU")
    pin = SPEED/"head35/verify36/transfer.json"
    if digest(pin)!=PIN["transfer_sha256"] or read(pin)["profiler"]!=digest(profile_cli.__file__):
        raise ValueError("Profiler changed")
    dest = REC/"results/R711-all"
    dest.mkdir()
    total,detail,kernels,passes,clock = [],[],[],[],{}
    inventory = {}
    for study,mode,arm in product(DATASETS,specimens.MODES,specimens.ARMS):
        with timed(clock,study+"_"+mode+"_"+arm):
            folder,label = specimens.source(study,mode,arm,None)
            inputs,target = specimens.reference(study,mode,arm)
            launch = read(folder/"manifest.json")
            metrics = read(folder/"metrics.json")
            settings = metrics["metadata"]
            counts = metrics["counts"]
            specimens.validate_command(folder,launch,mode,arm)
            if (target["source"]!=label or target["manifest"]!=digest(folder/"manifest.json") or
                    target["job_number"]!=launch["job"] or inputs!=launch["inputs"] or
                    int(target["cpus"])!=settings["cpu_budget"] or
                    int(target["genes"])!=counts["genes"] or int(target["groups"])!=counts["orthogroups"]):
                raise ValueError("Unverified log")
            meta = dict(study=study,source=label,job_number=launch["job"],mode=mode,arm=arm,
                        cpus=settings["cpu_budget"])
            work = {k:counts[k] for k in WORK}
            if inventory.setdefault(study,work)!=work:
                raise ValueError("Upstream work changed")
            profiled = study!="ob" and arm=="control"
            if profiled:
                raw,graphs = worker(folder,meta,target,counts)
                kernels.extend(raw)
                passes.extend(graphs)
            output = stages(metrics,mode,arm)
            detail.extend(dict(**meta,**r) for r in output)
            total.append(dict(**meta,profiled=profiled,wall_s=metrics["wall_s"],
                cpu_s=metrics["user_cpu_s"]+metrics["system_cpu_s"],
                peak_tree_rss=metrics["peak_process_tree_rss_bytes"],**work,
                **{k:v for k,v in counts.items() if k.startswith("recovery_")},
                groups=counts["orthogroups"],manifest=target["manifest"],metrics=digest(folder/"metrics.json"),
                trace=digest(folder/"profile.json") if profiled else None))
    for k,v in dict(cli=total,timers=detail,kernels=kernels,passes=passes).items():
        table(dest/(k+".tsv"),v)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="all",clock=clock,
            script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run()
