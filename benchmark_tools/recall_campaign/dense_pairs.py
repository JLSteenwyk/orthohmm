"""Independently score dense-panel calls on the full and shared species sets."""
import argparse
from collections import Counter
import json
from math import isclose
from pathlib import Path

import dense_cases as panel
import synthetic_pairs as parser


def reference(folder,seed,n):
    label, truth = panel.verify(folder,seed,n)
    file = panel.path(folder,seed,n)/"truth.json"
    return parser.labels(folder,dict(seed=seed,genes=label["genes"],positive_pairs=label["pairs"],
                         truth_path=file.relative_to(folder),portable_truth=parser.sim.canonical(truth)))


def statistics(groups,pairs,ref):
    owners,positive,families = ref
    kept = {p for p in pairs if p[0] in owners and p[1] in owners}
    trimmed = [[g for g in part if g in owners] for part in groups]
    relevant = [part for part in trimmed if part]
    flat = [g for part in relevant for g in part]
    if set(flat)!=set(owners) or len(flat)!=len(owners) or not kept:
        raise ValueError("Incomplete partition or calls")
    if any(owners[a]==owners[b] or a>=b for a,b in kept):
        raise ValueError("Unexpected pair key")
    result = parser.score(kept,relevant,ref)
    # Count interspecies comparisons directly by accumulating the taxa in turn.
    seen = universe = 0
    for count in Counter(owners.values()).values():
        universe += count*seen
        seen += count
    negatives = universe-len(positive)
    if negatives<=0 or result["fp"]>negatives:
        raise ValueError("Invalid negative universe")
    key = result.pop("calls")
    count = result.pop("predicted_pairs")
    return dict(result,genes=seen,positives=len(positive),calls=count,
                tn=negatives-result["fp"],fnr=result["fn"]/len(positive),
                fpr=result["fp"]/negatives,singleton_fraction=result["singletons"]/seen,
                n_families=len(families),empty_founders=sum(not v for v in families),
                pair_digest=key,attempt_f1=result["f1"],attempt_recall=result["recall"])


def observe(output,arm,mode,full,anchor):
    if not anchor[0].items()<=full[0].items() or not anchor[1]<=full[1]:
        raise ValueError("Not a nested design")
    groups,pairs,_ = parser.infer(output,full[0],"orthofinder" if arm=="of" else arm,mode)
    return {"full":statistics(groups,pairs,full),"shared48":statistics(groups,pairs,anchor)}


def compare(observed,stored):
    if stored["status"]!="complete" or stored.get("pair_digest")!=observed["pair_digest"]:
        raise ValueError("Different prediction")
    for k,v in observed.items():
        if k!="pair_digest" and not isclose(float(stored[k]),v,abs_tol=1.e-14,rel_tol=0):
            raise ValueError(("Different score",k,v,stored[k]))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("seed",type=int,choices=panel.SEEDS)
    p.add_argument("size",type=int,choices=panel.SIZES)
    p.add_argument("arm",choices=("control","recovery","of"))
    p.add_argument("mode",choices=("seq","phy"))
    p.add_argument("output",type=Path,help="OrthoHMM2 output directory or OrthoFinder -o directory")
    args = p.parse_args()
    refs = [reference(args.folder,args.seed,n) for n in (args.size,48)]
    seen = observe(args.output,args.arm,args.mode,*refs)
    for scope,v in seen.items():
        r, = panel.records("R706_scores",seed=str(args.seed),taxa=str(args.size),mode=args.mode,
                           scope=scope,arm=args.arm)
        compare(v,r)
    print(json.dumps(seen,sort_keys=True,allow_nan=False))
