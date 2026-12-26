"""R384. Independent full-denominator audit; retain both native and group endpoints."""
from collections import Counter
import os
import sys

import track_transfer as cli
from common import REC,digest,read,timed,write
from fragment_runs import audit
from panel import rows
from partial_review import source
from report import table
from rival_review import verify
from screen_report import cost
from stress_report import CONDITIONS,paired

ENDPOINTS = ("native","ancestral")


def cases(label,resources):
    lock = cli.lock()
    for size in cli.design.SIZES:
        for block in cli.design.BLOCKS:
            root,seeds = cli.design.design(size,block)
            stamp = digest(root/"target.json")
            study = cli.design.checked(size,block,stamp)
            if len(set(seeds))!=10:
                raise ValueError("Changed seeds")
            resources.append(dict(phase="generate",taxa=size,block=block,shard=-1,target=stamp,
                                  **cost(root/"verified.json")))
            for i in (0,1):
                tag = cli.key(size,block,i)
                folder = REC/f"results/{label}-{tag}"
                receipt = source(folder)
                meta = read(folder/"inputs.json")
                if (meta["tag"]!=receipt["dataset"] or receipt["dataset"]!=tag or
                   meta["receipt"]!=stamp or lock!=meta["policy"] or len(set(meta["cores"]))!=4 or
                   receipt["job"]!=meta["job"]):
                    raise ValueError("Wrong generation or decision")
                resources.append(dict(phase="inference",taxa=size,block=block,shard=i,target=stamp,
                                      **cost(folder/"verified.json")))
                controls = list(rows(folder/"attempts.tsv"))
                answers = list(rows(folder/"scores.tsv")) if (folder/"scores.tsv").is_file() else []
                scored = {(v["condition"],int(v["seed"])):v for v in answers}
                if len(scored)!=len(answers) or len(controls)!=10:
                    raise ValueError("Duplicate outcome")
                for record,before in zip(cli.split(study,i),controls,strict=True):
                    key = record["parent"]
                    root_ = folder/key
                    stage = f"track{size}"
                    status = read(root_/"status.json")
                    if (int(before["block"])!=block or int(before["seed"])!=record["seed"] or
                        before["condition"]!=record["condition"] or before["stage"]!=stage or
                        before["truth"]!=record["truth_sha256"] or before["status"]!=status["status"]):
                        raise ValueError("Changed pairing")
                    answer = scored.pop((record["condition"],record["seed"]),None)
                    if (answer is not None)!=(status["status"]=="complete"):
                        raise ValueError("Outcomes omitted")
                    yield size,block,stage,record,root_,status,answer,receipt
                if scored:
                    raise ValueError("Unpaired answers")


def contrasts(scores,attempts):
    if len(attempts)!=120:
        raise ValueError("Unexpected denominator")
    for size in cli.design.SIZES:
        expected = {(seed,c) for block in cli.design.BLOCKS for seed in cli.design.design(size,block)[1]
                     for c in CONDITIONS}
        all_ = [r for r in attempts if r["taxa"]==size]
        if expected!={(r["seed"],r["condition"]) for r in all_} or len(all_)!=60:
            raise ValueError("Mismatched cohort")
        complete = {(r["seed"],r["condition"]) for r in all_ if r["status"]=="complete"}
        for endpoint in ENDPOINTS:
            part = [r for r in scores if r["taxa"]==size and r["endpoint"]==endpoint]
            if len(part)!=len(complete) or complete!={(r["seed"],r["condition"]) for r in part}:
                raise ValueError("Lost an endpoint")
            for cond in (*CONDITIONS,"both"):
                subset = [r for r in part if cond in ("both",r["condition"])]
                for item in paired(cli.CHOICE,cond,subset):
                    yield dict(taxa=size,endpoint=endpoint,**item)


def gates(intervals,scores,attempts):
    for size in cli.design.SIZES:
        records = [r for r in attempts if r["taxa"]==size and r["status"]=="complete"]
        pairs = sum(n==2 for n in Counter(r["seed"] for r in records).values())
        for ep in ENDPOINTS:
            part = [r for r in scores if r["taxa"]==size and r["endpoint"]==ep]
            measures = [r for r in intervals if r["taxa"]==size and r["endpoint"]==ep]
            mean_ok = len(measures)==9 and min(r["delta"] for r in measures)>=0
            gain = sum(r["d_tp"] for r in part)
            errors = sum(r["d_fp"] for r in part)
            if any(r["d_tp"]<0 or r["d_fp"]<0 for r in part):
                raise ValueError("Expected nested sets")
            yield dict(taxa=size,endpoint=ep,attempted=60,complete=len(records),pairs=pairs,
                tp=gain,fp=errors,precision_of_additions=gain/(gain+errors) if gain+errors else None,
                changes=sum(r["d_tp"]+r["d_fp"]>0 for r in part),
                negative=sum(r["d_precision"]<0 for r in part),
                preserves=mean_ok,passed=mean_ok and pairs>=4 and gain>0)


def run(dest,label):
    dest.mkdir()
    resources,attempts,work,scores,errors,clock = [],[],[],[],[],{}
    for size,block,stage,record,root,control,answer,binding in cases(label,resources):
        key = record["parent"]
        with timed(clock,key):
            common = dict(taxa=size,stage=stage,block=block,condition=record["condition"],seed=record["seed"])
            prepared = cli.sim_cli.case_inputs(record,stage)
            info,calls = audit(root,"phy",control,prepared)
            if (info["log"]!=control["log"] or info.get("audit")!=control.get("audit") or
                 (calls is None)!=(answer is None)):
                raise ValueError("Unverified control")
            attempts.append(dict(**common,status=control["status"],job=binding["job"],truth=control["truth"],
                  log=info["log"],audit=info.get("audit"),wall_s=control["wall_s"],cpu_s=control["cpu_s"],
                  peak_kib=control["max_process_kib"]))
            if answer is None:
                continue
            path = root.parent/("overlay_"+key)/"placements.npz"
            out,bad = verify(root,path,record,control,answer)
            for r in out:
                tp,fp = r["d_tp"],r["d_fp"]
                scores.append(dict(**common,**r,retained_tp=r["tp"]-tp,retained_fp=r["fp"]-fp,
                    lost_tp=0,removed_fp=0,marginal=tp/(tp+fp) if tp+fp else None))
            errors.append(dict(**common,**bad))
            stat = binding["clock"]["addition_"+key]
            work.append(dict(**common,**stat,sha=digest(path),**{k:answer[k] for k in
                        ("triples","slots","directions","initial_scored","quartets",
                         "initial_joins","joins","unfiltered","additions","conflicts")}))
    intervals = list(contrasts(scores,attempts))
    decisions = list(gates(intervals,scores,attempts))
    for name,entries in (("attempts",attempts),("resources",resources),("work",work),("scores",scores),
              ("errors",errors),("intervals",intervals),("gate",decisions)):
        if entries:
            table(dest/(name+".tsv"),entries)
    write(dest/"verified.json",dict(dataset="transfer",job=os.environ["SLURM_JOB_ID"],clock=clock,
         lock=cli.lock(),source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
