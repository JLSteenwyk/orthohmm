"""J057. Independent eligibility from paired counts and comparison to removing the veto."""
from statistics import mean

from common import timed, task_cpus, write
from joint_evidence import base, code, finish, sources, verify
from joint_scores import tab
from report import table
import exterior_review as run
from exterior_review import review, reg, study, MODE, rule
from scope_experiment import earlier


SELECTION = "J057-selection"
PANELS = earlier.PANELS
CAUSES = ("add_ancient","add_recent","add_unrelated","remove_ancient","remove_recent","remove_unrelated")


def driver():
    return {**run.driver(), **code(__file__)}


def paths(root):
    return earlier.audit.paths(root)+[root/"J057-seq"]


def eligibility(row,spec):
    low = min(row[k+"_vs_R138_"+z] for k in PANELS for z in "pr")
    effective = min(row[k+"_vs_J047_f"] for k in PANELS)
    ok = (not spec["ablate"] and all(row[k+"_baseline_pass"] for k in PANELS)
          and min(row[k+"_lower_"+z] for k in PANELS for z in "pr")>=0
          and min(row[k+"_vs_J047_"+z] for k in PANELS for z in "prf")>0
          and min(row[k+"_vs_J047_d_gene_"+z] for k in PANELS for z in "pr")>=-.002
          and all(row[k+"_vs_J047_f"]>=.002 or row[k+"_vs_J047_errors"]>=.05 for k in PANELS))
    return dict(eligible=ok,min_pr=low,min_f1=effective)


def mechanism(raw,labels,decisions,name,panel):
    def get(index,key,omit=False):
        tag = ("ignore_" if omit else "")+name
        return [index[tag,k,v][key] for k,v in earlier.audit.WINDOWS if k in PANELS[panel]]
    def total(index,key,omit=False):
        return sum(int(z) for z in get(index,key,omit))
    def excess(index,key):
        lost = [int(a)-int(b) for a,b in zip(get(index,key,True),get(index,key),strict=True)]
        if any(x<0 for x in lost):
            raise ValueError("Veto created a new operation")
        return sum(lost)
    protected,lost = excess(raw,"lost_tp"),excess(raw,"removed_fp")
    n = excess(decisions,"splits")
    if (n!=excess(raw,"edits") or excess(raw,"added_tp") or excess(raw,"added_fp")
            or protected+lost!=excess(decisions,"changed")):
        raise ValueError("Unmatched removal of exterior check")
    out = dict(mode=MODE,policy=name,panel=panel,reverted=n,protected_tp=protected,unremoved_fp=lost)
    for k in earlier.gates.RATIOS:
        out["d_"+k] = mean(float(a)-float(b) for a,b in zip(get(raw,k),get(raw,k,True),strict=True))
    for key in CAUSES:
        out[key] = total(labels,key)
        out["withheld_"+key] = excess(labels,key)
    if (sum(out[k] for k in CAUSES[:3])!=total(raw,"added_fp")
            or sum(out[k] for k in CAUSES[3:])!=total(raw,"removed_fp")
            or sum(out["withheld_"+k] for k in CAUSES)!=lost):
        raise ValueError("Incomplete error classes")
    return out


def run_selection():
    if task_cpus()!=1:
        raise ValueError("One CPU for selection")
    root = base()
    clock, src, initial = {},sources(paths(root)),driver()
    dest = root/SELECTION
    dest.mkdir()
    folder = root/"J057-seq"
    with timed(clock,"inputs"):
        seal = verify(folder)
        meta = study.settings(root)
        if (seal["driver"]!=run.driver() or seal["source"]!=sources(run.paths(root))
                or seal["settings"]!=meta):
            raise ValueError("Incomplete prior comparison")
        def index(f):
            return reg.unique(tab(f),("policy","key","view"))
        raw = index(folder/"R138_histories.tsv")
        labels = index(folder/"causes.tsv")
        grid = meta["rules"]
        ranks = reg.unique(tab(folder/"ranking.tsv"),("policy",))
        decisions = index(study.verify_decisions(root)/"decisions.tsv")
        if set(labels)!=set(decisions):
            raise ValueError("Unpaired error classes")
    with timed(clock,"score"):
        result = review.decoded(folder,MODE,meta,earlier.audit.controls(root),decisions)
        permitted,mechanisms = [],[]
        for name,row in result.items():
            if name not in grid:
                row.update(eligible=False,min_pr="NA",min_f1="NA",exclusions="reference")
                continue
            expected = eligibility(row,grid[name])
            before = ranks.pop((name,))
            reg.exact(before,dict(expected,eligible=str(expected["eligible"])))
            row.update(**expected,exclusions=before["exclusions"])
            if row["eligible"]:
                permitted.append((-row["min_f1"],-row["min_pr"],name))
            if not grid[name]["ablate"]:
                mechanisms.extend(mechanism(raw,labels,decisions,name,k) for k in PANELS)
        selected = min(permitted)[-1] if permitted else None
        choice = dict(seq=grid[selected] if selected else None,phy=None)
        for name,row in result.items():
            row["selected"] = name==selected
    if (ranks or len(mechanisms)!=48 or len(result)!=51 or choice["seq"]!=seal["chosen"]
            or src!=sources(paths(root)) or initial!=driver()):
        raise ValueError("Different selection or changed data")
    table(dest/"comparison.tsv",list(result.values()))
    table(dest/"mechanism.tsv",mechanisms)
    write(dest/"choice.json",choice)
    finish(dest,clock,src,initial,choice=choice)


if __name__=="__main__":
    run_selection()
