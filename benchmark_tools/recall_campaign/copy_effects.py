"""R794. Reconcile held-fixed populations and quantify effects by history, not by pair."""
from itertools import product

import numpy as np

import broad_report as panel
from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records, check


TAXA = ("50", "51")
ARMS = ("control", "recovery")
LABELS = ("positive", "negative")
PARTS = ("new", "joint", "lost", "outside")
POLICIES = ("observed", "no_large")
TREE_KEYS = ("candidates", "trees", "markers", "maximum", "matching")


def balanced(r, start, end):
    start, end = int(start), int(end)
    gain, loss, both = [int(r[k]) for k in ("gained", "lost", "retained")]
    if (min(gain, loss, both) < 0 or (start, end) != (int(r["before"]), int(r["after"]))
            or (start, end) != (loss+both, gain+both)):
        raise ValueError("Unbalanced transitions")
    return (gain, loss, both)


def compare(rows, old_scores, region, moves, parts):
    data = keyed(rows, "taxa", "mode", "seed", "scope", "arm", "policy")
    original = keyed(old_scores, "taxa", "mode", "seed", "scope", "arm")
    support = keyed(region, "taxa", "mode", "seed", "eligibility", "label")
    changes = keyed(moves, "taxa", "mode", "seed", "scope", "arm")
    cells = keyed(parts, "taxa", "mode", "seed", "arm", "eligibility", "label")
    n = len(panel.SEEDS) * 2 * len(TAXA)
    if len(data) != n*8 or len(support) != n*8:
        raise ValueError("Incomplete data")
    for size, mode, seed, arm, scope in product(TAXA, panel.MODES, map(str,panel.SEEDS), ARMS, panel.SCOPES):
        case = size, mode, seed
        key = (*case, scope, arm)
        a, b = [data[(*key,p)] for p in POLICIES]
        prior = original[key]
        for k in ("status","pair_digest"):
            if a[k] != prior[k]:
                raise ValueError("Original outcome changed")
        for k in (*panel.MEASURES, "genes", "positives", "tn", "singleton_fraction"):
            check(a[k], prior[k], k)
        if (a["genes"],a["positives"]) != (b["genes"],b["positives"]):
            raise ValueError("Ablation changed reference")
        full = data[(*case,"full",arm,"no_large")]
        if full["status"] != b["status"]:
            raise ValueError("Output missing on one scope only")
        if b["status"] != "complete":
            if (b["status"] != "no_eligible_markers" or mode != "phy"
                    or any(b[k] != "NA" for k in (*panel.MEASURES[:-2],"pair_digest"))
                    or float(b["attempt_f1"]) or float(b["attempt_recall"])):
                raise ValueError("Invalid abstention")
            continue
        tp, fp, fn, tn = [int(b[k]) for k in ("tp","fp","fn","tn")]
        if (min(tp,fp,fn,tn)<0 or tp+fp != int(b["calls"]) or tp+fn != int(b["positives"])
                or int(a["fp"])+int(a["tn"]) != fp+tn):
            raise ValueError("Incorrect counts")
        measured = dict(precision=tp/(tp+fp), recall=tp/(tp+fn), f1=2*tp/(2*tp+fp+fn),
                        fpr=fp/(fp+tn), fnr=fn/(tp+fn), attempt_recall=tp/(tp+fn),
                        attempt_f1=2*tp/(2*tp+fp+fn))
        for k,v in measured.items():
            check(b[k], v, k)
        change = changes.pop(key)
        for label, metric, loss in (("positive","tp","lost_tp"), ("negative","fp","removed_fp")):
            target = balanced(dict(gained=change["added_"+metric], lost=change[loss],
                                   retained=change["retained_"+metric], before=a[metric], after=b[metric]),
                              a[metric], b[metric])
            if scope == "shared48":
                grouped = []
                for part in PARTS:
                    obs = cells.pop((*case,arm,part,label))
                    ref = support[(*case,part,label)]
                    grouped.append(balanced(obs, ref[arm], obs["after"]))
                    if (mode == "seq" and arm == "control" and part != "outside"
                            and int(obs["after"]) != (int(ref["n"]) if part in ("new","joint") else 0)):
                        raise ValueError("Seq differs from revised co-memberships")
                if tuple(map(sum, zip(*grouped))) != target:
                    raise ValueError("Channel totals differ")
    if changes or cells:
        raise ValueError("Unexpected comparison")
    return data


def effects(data, weights):
    for size, scope, mode in product(TAXA, panel.SCOPES, panel.MODES):
        levels = {}
        for arm, policy in product(ARMS, POLICIES):
            levels[arm,policy] = np.array([
                [panel.point(data[size,mode,str(seed),scope,arm,policy][k]) for k in panel.MEASURES]
                for seed in panel.SEEDS])
        for arm, contrast, values, policy in contrasts(levels):
            tag = dict(taxa=size, mode=mode, scope=scope, arm=arm, contrast=contrast, policy=policy)
            yield from panel.summarize(weights, values, tag, panel.MEASURES)


def contrasts(levels):
    delta = {}
    for arm in ARMS:
        for policy in POLICIES:
            yield arm, "level", levels[arm,policy], policy
        delta[arm] = levels[arm,"no_large"] - levels[arm,"observed"]
        yield arm, "no_large_minus_observed", delta[arm], "both"
    yield "interaction", "difference_of_differences", delta["recovery"] - delta["control"], "both"


def phylogeny(data, rows, weights):
    trees = keyed(rows, "taxa", "seed", "arm", "policy")
    for size in TAXA:
        groups = []
        for seed in map(str, panel.SEEDS):
            if any(data[size,"phy",seed,"full",arm,"no_large"]["status"] != "complete" for arm in ARMS):
                for arm, policy in product(ARMS, POLICIES):
                    trees.pop((size,seed,arm,policy),None)
                continue
            pair = []
            for policy in POLICIES:
                a,b = [trees.pop((size,seed,arm,policy)) for arm in ARMS]
                if (any(a[k]!=b[k] for k in (*TREE_KEYS,"guide","clades","shared_clades","reference","tips"))
                        or int(a["tips"]) != int(size) or int(a["reference"]) != int(size)-2
                        or not 0<=int(a["matching"])<=int(a["clades"])<=int(a["reference"])):
                    raise ValueError("Guide, marker or family mismatch across recovery states")
                pair.append(a)
            a,b = pair
            shared = int(a["shared_clades"])
            if (shared != int(b["shared_clades"]) or not 0<=shared<=min(int(a["clades"]),int(b["clades"]))):
                raise ValueError("Unmatched rooted guide comparison")
            groups.append(dict(seed=seed, **{k:int(b[k])-int(a[k]) for k in TREE_KEYS},
                               lost=int(a["clades"])-shared, gained=int(b["clades"])-shared,
                               different_file=int(a["guide"]!=b["guide"])))
        by_seed = {r["seed"]:r for r in groups}
        for field in (*TREE_KEYS, "lost","gained","different_file"):
            x = np.array([by_seed.get(str(s),{}).get(field,np.nan) for s in panel.SEEDS])
            yield dict(taxa=size, measure=field, **panel.describe(weights,x))
    if trees:
        raise ValueError("Extra guide tree record")


def run():
    data = compare(records("R793_scores"), records("R706_scores"), records("R790_rescue"),
                   records("R793_changes"), records("R793_channels"))
    weights = panel.draws(61791)
    trees = list(phylogeny(data, records("R793_trees"), weights))
    table(HERE / "R794_effects.tsv", list(effects(data, weights)))
    table(HERE / "R794_trees.tsv", trees)
