"""R755. Attribute added native pairs; 'pure' refers only to founder origin, not correctness."""
from collections import Counter,defaultdict
from itertools import product

import numpy as np

from broad_report import SEEDS,SIZES,SCOPES,describe,draws
from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records


CHANNELS = ("same_source","hmm_complement","hmm_island")
CATEGORIES = ("same_founder_fp","short_cross_fp","long_cross_fp","unrelated_fp")


def bin_name(relation,stem):
    if relation=="different":
        if stem not in ("0.03","0.3"):
            raise ValueError("No double-founder stem")
        return "short_cross_fp" if stem=="0.03" else "long_cross_fp"
    if relation=="unrelated" and stem=="NA":
        return "unrelated_fp"
    if relation=="same" and stem in ("NA","0.03","0.3"):
        return "same_founder_fp"
    raise ValueError("Unknown history")


def index(origins,rows):
    expected = keyed((r for r in rows if r["mode"]=="phy" and r["contrast"]=="vs_control"),
                     "taxa","scope","seed")
    inventory = defaultdict(Counter)
    observed = defaultdict(Counter)
    for r in origins:
        key = r["taxa"],r["scope"],r["seed"]
        source,event,mix = r["channel"],r["event"],r["mixed"]
        tp,fp = int(r["tp"]),int(r["fp"])
        if (key not in expected or source not in CHANNELS or mix not in ("False","True")
                or event not in ("added","removed") or min(tp,fp)<0
                or (tp and r["relation"]!="same") or (event=="removed" and source!="same_source")):
            raise ValueError("Unmatched change or impossible truth")
        category = bin_name(r["relation"],r["stem"])
        if event=="removed":
            observed[key].update(lost_tp=tp,removed_fp=fp)
            continue
        observed[key].update(added_tp=tp,added_fp=fp)
        for channel,kind in product((source,"all"),(mix,"all")):
            layer = inventory[key,channel,kind]
            layer.update(tp=tp,fp=fp)
            layer[category] += fp
            if r["stem"]=="0.03":
                layer["short_tp"] += tp
            elif r["stem"]=="0.3":
                layer["long_tp"] += tp
            else:
                layer["other_tp"] += tp
    for key,pair in expected.items():
        if any(int(pair[k])!=observed[key][k] for k in ("added_tp","added_fp","lost_tp","removed_fp")):
            raise ValueError("Transition inventory mismatch")
    return expected,inventory


def summarize(available,catalog,w):
    for n,scope,channel,mix in product(SIZES,SCOPES,(*CHANNELS,"all"),("False","True","all")):
        keys = [(str(n),scope,str(seed)) for seed in SEEDS]
        data = [catalog[k,channel,mix] for k in keys]
        pooled = sum(data,Counter())
        tp,fp = pooled["tp"],pooled["fp"]
        if (sum(pooled[k] for k in CATEGORIES)!=fp or
                sum(pooled[k] for k in ("short_tp","long_tp","other_tp"))!=tp):
            raise ValueError("Incomplete origin assignment")
        rates = np.array([v["tp"]/(v["tp"]+v["fp"]) if v["tp"]+v["fp"] else np.nan for v in data])
        stats = describe(w,rates)
        yield dict(taxa=n,scope=scope,channel=channel,mixed=mix,
                   completed=sum(k in available for k in keys),active=stats["n"],
                   histories_with_fp=sum(v["fp"]>0 for v in data),tp=tp,fp=fp,
                   **{k:pooled[k] for k in (*CATEGORIES,"short_tp","long_tp","other_tp")},
                   pooled_ppv=tp/(tp+fp) if tp+fp else None,mean_active_ppv=stats["mean"],
                   low=stats["low"],high=stats["high"],valid_draws=stats["valid_draws"])


def run():
    verified = index(records("R706_origins"),records("R706_changes"))
    table(HERE/"R755_origins.tsv",list(summarize(*verified,draws())))


if __name__=="__main__":
    run()
