"""Count affected calls by source and sensitivity panel. Not a reclassification."""
import argparse
from collections import Counter
import os
import numpy as np

from common import HERE, REC, write, timed, digest
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from screen_islands import controls
from sensitivity import blocks, ends
from strata import swiss_masks


def label(g, copies, x, y, mode, added):
    if mode == "phy" and g[x] == g[y]:
        return "root"
    if not added:
        if mode == "phy" or g[x] != g[y]:
            raise ValueError("Unexpected deletion")
        return "core_split"
    if g[x] == g[y] or copies[x] != copies[y]:
        raise ValueError("Unattributed restored link")
    return "single_copy" if copies[x] else "complement"


def changes(ref, old, new):
    for added, a, b in ((True, new, old), (False, old, new)):
        for i in np.flatnonzero(a.tp & ~b.tp):
            yield added, True, ref.x[i], ref.y[i], ref.fi[i]
        keys = sorted(a.fp - b.fp)
        for (x, y), key in zip(zip(*ends(ref, keys)), keys):
            fi = ref.fi[key] if ref.macro else (key[0] if ref.name == "OrthoBench" else None)
            yield added, False, x, y, fi


def classify(d, r, mode, old, new, g, copies):
    dropped = [int(z["index"]) for z in rows(HERE/"R162_sensitivity.tsv") if
        z["mode"] == mode and z["endpoint"] == r.name and z["subset"] == "drop_taxon"
        and (float(z["d_precision"]) < 0 or float(z["d_recall"]) < 0)]
    splits = list(blocks(r))
    if r.name == "SwissTrees":
        mask = swiss_masks(d, r)["upper_dup"]
        high = np.bincount(r.fi[mask], minlength=len(r.families)) > 0
        splits = [("upper_dup", high), ("lower_dup", ~high)]
    raw, weighted, families = Counter(), Counter(), set()
    seen = set()
    for added, positive, x, y, fi in changes(r, old, new):
        channel = label(g, copies, x, y, mode, added)
        key = ("added_" if added else "removed_")+("tp" if positive else "fp")
        if r.name == "OrthoBench":
            weight = r.weights[fi]
        else:
            weight = 1.
        included = ["full"]
        included.extend("drop_"+str(i) for i in dropped if d.sp[x] != i and d.sp[y] != i)
        included.extend(name for name, use in splits if use[fi])
        for subset in included:
            seen.add((subset, channel))
            raw[subset, channel, key] += 1
            weighted[subset, channel, key] += weight
            if fi is not None and r.name in ("OrthoBench", "SwissTrees", "Three Kingdoms"):
                families.add((subset, channel, key, fi))
    metrics = ("added_tp","added_fp","removed_tp","removed_fp")
    totals = new.change(old)
    for k in metrics:
        if sum(n for (s,c,z),n in raw.items() if s == "full" and z == k) != totals["lost_tp" if k=="removed_tp" else k]:
            raise ValueError("Disagreement with R135")
    counts = Counter((s,c,k) for s,c,k,_ in families)
    for subset, channel in sorted(seen):
        data = dict(endpoint=r.name, mode=mode, subset=subset, channel=channel)
        for k in metrics:
            data[k] = raw[subset,channel,k]
            data["weighted_"+k] = weighted[subset,channel,k]
            if r.name in ("OrthoBench","SwissTrees","Three Kingdoms"):
                data["families_"+k] = counts[subset,channel,k]
        tp, fp = [weighted[subset,channel,k] for k in metrics[:2]]
        data["marginal_precision"] = tp/(tp+fp) if tp+fp else None
        yield data


def run(dataset, dest):
    dest.mkdir(parents=True)
    clock = {}
    with timed(clock,"audit"):
        d = Dataset(dataset)
        _, seq, _, phy, control = controls(d)
        trace = []
        for mode, g in (("seq",seq),("phy",phy)):
            chosen = cache(d,"R135",mode)
            for r, old in zip(d.refs, control[mode]):
                new = (Outcome(r,pairs=chosen["keys"]) if mode=="phy" and r.qfo else
                    Outcome(r,groups=chosen["groups"]))
                trace.extend(classify(d,r,mode,old,new,g,chosen["islands"]))
    table(dest/"channels.tsv",trace)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
            source=digest(__file__),files={"channels.tsv":digest(dest/"channels.tsv")}))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args = p.parse_args()
    run(args.dataset, REC/f"results/{args.run}")
