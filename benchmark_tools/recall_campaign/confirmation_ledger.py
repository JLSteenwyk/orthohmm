"""R222. Link the eight production confirmations to output counts and scorer receipts."""
import argparse
import hashlib
import json

from common import HERE,PHY,REC,PIN,WORKING,read,digest
from confirmation_design import check_build,FREEZE
from panel import rows
from report import table
from screen_report import cost
from singleton_check import counts
from timed_results import record as matched

PANEL={
    "R139":("qfo","phy",32),
    "R140":("ygob","phy",8),
    "R141":("ygob","seq",8),
    "R142":("ob","phy",8),
    "R143":("three","phy",8),
    "R144":("qfo","seq",12),
    "R145":("ob","seq",8),
    "R146":("three","seq",8),
}


def validate_files(folder):
    certificate=read(folder/"verified.json")
    for key,expected in certificate["files"].items():
        if digest(folder/key)!=expected:
            raise ValueError("Changed product: "+key)
    return certificate


def verify_counts(measured,observed,scorecards,mode):
    # R138's singletons counter counts only inserts. Use the partition itself.
    if observed["genes"]!=measured["genes"] or observed["orthogroups"]!=measured["orthogroups"]:
        raise ValueError("Incomplete CLI partition")
    if not scorecards:
        raise ValueError("Unscored confirmation")
    for row in scorecards:
        if (row["mode"]!=mode or int(row["groups"])!=observed["orthogroups"] or
                int(row["singletons"])!=observed["singletons"]):
            raise ValueError("Independent membership summary differs")
    if mode=="phy":
        if measured["phylogeny_root_hogs"]!=observed["orthogroups"]:
            raise ValueError("Root partition differs")
        if any(measured[k] for k in ("phylogeny_checkpoint_hits","phylogeny_remapped_checkpoint_hits",
                                     "phylogeny_species_tree_checkpoint_hit")):
            raise ValueError("Reused tree work")


def verify_stages(metrics,check):
    if set(metrics["stages"])!=set(check["stages_wall_s"]):
        raise ValueError("Stage inventory differs")
    for k,m in metrics["stages"].items():
        if m["wall_s"]!=check["stages_wall_s"][k] or min(m["wall_s"],m["system_cpu_s"],m["user_cpu_s"])<0:
            raise ValueError("Stage accounting mismatch")
        yield dict(stage=k,wall_s=m["wall_s"],cpu_s=m["system_cpu_s"]+m["user_cpu_s"],
                   peak_tree_rss=m["peak_process_tree_rss_bytes"])


def entry(label):
    dataset,mode,cpus=PANEL[label]
    timing=label=="R139"
    directory="production" if timing else "confirmation"
    run=REC/directory/f"{label}-{dataset}-{mode}"
    audit_id="R158" if dataset=="ygob" else "R159" if mode=="seq" else "R160"
    folder=REC/f"results/{audit_id}-{dataset}"
    rc=validate_files(run)
    check=read(run/"validation.json")
    launch=read(run/"manifest.json")
    if (launch["runner"]!=digest(HERE/("fresh_cli.py" if timing else "accuracy_cli.py"))
          or launch["code"]!=read(REC/"frozen01.json")["files"]
          or launch["freeze_sha"]!=FREEZE or not launch["recovery"]):
        raise ValueError("Unknown command")
    log=read(run/"metrics.json")
    selected=log["metadata"]
    if (log["status"]!="complete" or selected["accuracy_profile"]!="high_sensitivity"
            or selected["clustering"]!="leiden" or selected["search_result_order"]!="canonical"
            or not selected["family_recovery"] or (mode=="phy")!=(selected.get("phylogeny")=="reconcile")):
        raise ValueError("Unexpected mode")
    cert=validate_files(folder)
    report=read(folder/(f"{mode}_verified.json" if dataset=="ygob" else "audit.json"))
    if not timing and (launch["scope"]!="accuracy_only" or report["scope"]!="accuracy_only"):
        raise ValueError("Not matched timing")
    for info in (rc,launch,report):
        if (info["dataset"],info["mode"],info["job"])!=(dataset,mode,rc["job"]):
            raise ValueError("Inconsistent experiment")
    if (len(set(launch["cpus"]))!=cpus or report["cpus"]!=cpus
            or report["receipt"]!=digest(run/"verified.json")):
        raise ValueError("Wrong allocation or control")
    if launch["inputs"]!={p.name:digest(p) for p in (run/"input").iterdir()}:
        raise ValueError("Replaced proteins")
    paths=run/"out"
    if digest(paths/WORKING/"orthohmm_edges.txt")!=report["edges"]:
        raise ValueError("Changed graph")
    scorecards=[r for r in rows(folder/"scores.tsv") if r["mode"]==mode and r.get("arm","recovery")=="recovery"]
    observed=counts(run)
    measured=log["counts"]
    verify_counts(measured,observed,scorecards,mode)
    if check["genes"]!=observed["genes"] or check["groups"]!=observed["orthogroups"]:
        raise ValueError("Unexpected validation result")
    if dataset!="ygob":
        anchor={(r["dataset"],r["mode"],r["endpoint"]):r for r in rows(HERE/"R135_scores.tsv")}
        if len(scorecards)!=(3 if dataset=="qfo" else 1):
            raise ValueError("Missing benchmark")
        for s in scorecards:
            old=anchor[dataset,mode,s["endpoint"]]
            for key in ("tp","fp","fn","precision","recall","f1","fragmented","pieces","groups","singletons"):
                if not matches(s.get(key,"NA"),old[key]):
                    raise ValueError("Replay disagreement "+key)
    meta=dict(experiment=label,dataset=dataset,mode=mode,scope=report["scope"],job=rc["job"],cpus=cpus,
              audit=audit_id,audit_job=cert["job"])
    data=dict(**meta,**observed,cli_singletons=measured["singletons"],
          input_sha=hashlib.sha256(json.dumps(launch["inputs"],sort_keys=True).encode()).hexdigest(),
          app=PIN["production_candidate"]["sha"],freeze=FREEZE,execution=digest(run/"verified.json"),
          verification=digest(folder/"verified.json"),search=report["search"],edges=report["edges"],
          partition=check["partition"],output=check["output"],membership=digest(paths/"orthohmm_orthogroups.txt"))
    if mode=="phy":
        extra=check["recovery"]
        if (extra["cross_family_pairs"]!=report["cross_family_pairs"] or extra["families"]!=report["parents"]
                or extra["evidence"]!=report["evidence"] or extra["root_choices"]!=report["choices"]
                or measured["phylogeny_ortholog_pairs"]!=report.get("pairs",report.get("native_pairs"))
                or measured["phylogeny_reconciled_families"]!=report["gene_trees"]
                or digest(paths/PHY/"orthohmm_recovery.tsv")!=check["recovery_sha256"]):
            raise ValueError("Tree evidence differs")
        data.update(**{k:report[k] for k in ("tree","upstream","alignments","gene_trees","seeds","candidate",
                                           "merges","parents","cross_family_pairs")},
            **{k:extra[k] for k in ("source_families",)},**extra["evidence"],**extra["root_choices"],
            pairs=check["pairs"],events=check["events"],recovery=check["recovery_sha256"])
    resources=dict(**meta,cli_wall_s=log["wall_s"],cli_cpu_s=log["system_cpu_s"]+log["user_cpu_s"],
                   cli_peak_tree_rss=log["peak_process_tree_rss_bytes"],rss=log["rss_measurement"],
                   free_at_start=launch["free_bytes"],load1=launch["load"][0])
    if timing:
        check_timing=matched(run,pilot=False,freeze=FREEZE)
        resources.update({k:check_timing[k] for k in ("wall_s","cpu_s","peak_rss_bytes","peak_anon_bytes",
                    "utilization","task_memory_peak_bytes","other_busy_cores","busy_siblings")})
    if "pair_sha" in report:
        data.update(packed_pair_sha=report["pair_sha"],packed_pairs=report["pairs"])
    stages=[dict(**meta,**r) for r in verify_stages(log,check)]
    return data,resources,stages,dict(**meta,**measured),scorecards,folder


def matches(value,reference):
    if reference=="NA" or value=="NA":
        return reference==value
    return float(value)==float(reference)


def build(selected):
    check_build()
    all_rows={k:[] for k in ("ledger","resources","stages","counts")}
    records={k:[] for k in ("R159","R160")}
    costs={k:[] for k in records}
    for label in selected:
        ledger,resource,stages,counters,result,folder=entry(label)
        if ledger["audit"] in records:
            tag=ledger["audit"]
            records[tag].extend(result)
            costs[tag].append(dict(run=tag,dataset=ledger["dataset"],**cost(folder/"verified.json")))
        all_rows["ledger"].append(ledger)
        all_rows["resources"].append(resource)
        all_rows["stages"].extend(stages)
        all_rows["counts"].append(counters)
        print(label,ledger["job"],ledger["scope"],ledger["singletons"],"singletons")
    if set(selected)==set(PANEL) and len(selected)==len(PANEL):
        for d in ("ob","qfo","three","ygob"):
            pair=[r for r in all_rows["ledger"] if r["dataset"]==d]
            if len(pair)!=2 or any(pair[0][k]!=pair[1][k] for k in ("input_sha","search","edges","genes")):
                raise ValueError("Mode input mismatch")
        for k,v in all_rows.items():
            table(HERE/f"R222_{k}.tsv",v)
        for tag,results in records.items():
            table(HERE/f"{tag}_scores.tsv",results)
            table(HERE/f"{tag}_jobs.tsv",costs[tag])


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("selected",nargs="*")
    q=p.parse_args()
    build(q.selected or list(PANEL))
