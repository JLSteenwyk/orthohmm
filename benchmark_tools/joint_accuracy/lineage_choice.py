"""J052. Verify counts, contrasts, eligibility and tie breaking independently."""
from collections import defaultdict
from statistics import mean

from common import task_cpus, timed, write
from joint_evidence import base, code, finish, sources, verify
from joint_scores import tab
from report import table
import lineage_review as review
from lineage_review import rules, study, PANELS, cases
import scope_choice as earlier
from scope_choice import reg, gates, prior, audit


SELECTION = "J052-selection"


def paths(root):
    return audit.paths(root)+[root/f"J052-{m}" for m in cases.MODES]


def driver():
    return {**review.driver(), **code(__file__)}


def eligibility(rule, row):
    cost = (int(rule["agree_add"]) + int(rule["agree_drop"]) + int(rule["add"] in ("P","S"))
            + int(rule["add"] == "S") + int(rule["drop"] in ("H","W","Q"))
            + int(rule["drop"] in ("W","Q")))
    main = [row[k+"_vs_R138_"+z] for k in PANELS for z in "pr"]
    effects = [row[k+"_vs_R138_f"] for k in PANELS]
    extra = [row[k+"_vs_J047_"+z] for k in PANELS for z in "pr"]
    changes = [row[k+"_vs_J047_f"] for k in PANELS]
    ok = (bool(rule["add"] and rule["drop"])
          and all(row[k+"_baseline_pass"] for k in PANELS)
          and min(row[k+"_"+z] for k in PANELS for z in ("joins","splits")) > 0
          and min(row[k+"_lower_"+z] for k in PANELS for z in "pr") >= 0
          and min(extra) >= -.005 and (min(changes) >= .002 or min(extra+changes) > 0))
    return dict(cost=cost,min_pr=min(main),min_f1=min(effects),eligible=ok)


def measures(folder, mode, data, name, grid, counts):
    row = dict(mode=mode,policy=name)
    for key, keys in PANELS.items():
        summary = earlier.check(folder, mode, "R138", keys, name, data)
        selected = [r for r in data["R138","decoded"][name] if r["key"] in keys]
        lower = {r["metric"]:r["lower"] for r in gates.paired(selected,keys,cases.views(keys[0]))}
        other = earlier.check(folder, mode, "J047", keys, name, data) if name in grid else None
        row[key+"_baseline_pass"] = summary["eligible"] == "True"
        for k,z in zip(gates.RATIOS,"prf",strict=True):
            row[key+"_"+z] = summary[k]
            row[key+"_vs_R138_"+z] = summary["d_"+k]
            row[key+"_lower_"+z] = lower["d_"+k]
            row[key+"_vs_J047_"+z] = other["d_"+k] if other else "NA"
        for z in ("joins","splits"):
            row[key+"_"+z] = sum(int(r[z]) for r in counts if r["key"] in keys)
        for k in ("other_d_precision","founder_d_precision","d_gene_p","d_gene_r",
                  "min_rate_precision","min_rate_recall"):
            row[key+"_"+k] = summary[k]
    return row


def examine(root, mode, control):
    folder = root/f"J052-{mode}"
    meta = study.spec(root,mode)
    seal = verify(folder)
    if (seal["driver"] != review.driver() or seal["settings"] != meta
            or seal["source"] != sources(review.paths(root,mode))):
        raise ValueError("Readback changed")
    j039, j047 = meta["base"]["policy"], meta["reference"]["policy"]
    grid = rules.policies(mode)
    references = ("R138",j039,j047)
    decisions = reg.unique(tab(study.audit(root,mode)/"decisions.tsv"), ("policy","key","view"))
    ranks = reg.unique(tab(folder/"ranking.tsv"), ("policy",))
    raw, changes = [reg.unique(tab(folder/f"{tag}_histories.tsv"), ("policy","key","view"))
                    for tag in ("R138","J047")]
    histories = len(audit.WINDOWS)
    if (len(raw) != (len(grid)+len(references))*histories or len(changes) != len(grid)*histories
            or len(decisions) != len(changes) or len(ranks) != len(grid)):
        raise ValueError("Different history coverage")
    data = {("R138","decoded"):{}, ("J047","decoded"):{}}
    output, accepted = [], []
    for name in (*references, *grid):
        data["R138","decoded"][name] = [dict(audit.decode(raw[name,k,v],mode,control,raw["R138",k,v]),
                                        policy=name) for k,v in audit.WINDOWS]
        counts = []
        if name in grid:
            data["J047","decoded"][name] = [dict(prior.compare(raw[name,k,v],raw[j047,k,v],changes[name,k,v]),
                                            policy=name) for k,v in audit.WINDOWS]
            for k,v in audit.WINDOWS:
                item = decisions[name,k,v]
                if int(item["joins"]) + int(item["splits"]) != int(raw[name,k,v]["edits"]):
                    raise ValueError("Operation counts disagree")
                counts.append(item)
        row = measures(folder,mode,data,name,grid,counts)
        if name in grid:
            expected = eligibility(grid[name],row)
            r = ranks.pop((name,))
            reg.exact(r, dict(expected,mode=mode,eligible=str(expected["eligible"])))
            if expected["eligible"]:
                accepted.append((-expected["min_pr"],-expected["min_f1"],expected["cost"],name))
            row.update(**expected,exclusions=r["exclusions"])
        else:
            row.update(cost="NA",min_pr="NA",min_f1="NA",eligible=False,exclusions="reference")
        output.append(row)
    choice = grid[min(accepted)[-1]] if accepted else None
    if seal["chosen"] != choice or ranks or any(records for (_,key),records in data.items() if key!="decoded"):
        raise ValueError("Incomplete or different nomination")
    for r in output:
        r.update(selected=choice is not None and r["policy"]==choice["policy"],pareto=prior.pareto(r,output))
        for k in PANELS:
            for z in "prf":
                r[k+"_vs_J039_"+z] = mean(float(raw[r["policy"],h,v][gates.RATIOS["prf".index(z)]])
                                      -float(raw[j039,h,v][gates.RATIOS["prf".index(z)]])
                                      for h,v in audit.WINDOWS if h in PANELS[k])
    return output,choice


def run():
    if task_cpus() != 1:
        raise ValueError("One CPU for selection")
    root = base()
    src,initial = sources(paths(root)),driver()
    dest = root/SELECTION
    dest.mkdir()
    clock,choice,summary = {},{},[]
    with timed(clock, "controls"):
        controls = audit.controls(root)
    for mode in cases.MODES:
        with timed(clock,mode):
            rows,choice[mode] = examine(root,mode,controls)
            summary.extend(rows)
    if len(summary)!=112 or src!=sources(paths(root)) or initial!=driver():
        raise ValueError("Incomplete or changed readback")
    table(dest/"comparison.tsv",summary)
    write(dest/"choice.json",choice)
    finish(dest,clock,src,initial,choice=choice)


if __name__ == "__main__":
    run()
