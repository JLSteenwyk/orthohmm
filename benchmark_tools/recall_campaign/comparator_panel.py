"""R273. Independently recover the matched panel and quantify endpoint weighting sensitivity."""
import gzip
import json
from math import fsum,isclose
import os
from pathlib import Path
import sys

from scipy.stats import rankdata

from common import HERE,REC,digest,read,timed,write
from panel import SOURCE,ENDPOINTS,NAMES,aggregate,load,rank,verify_table
from checkpoints import CHECKPOINTS,compose
from report import baseline_panel,table

STYLE = HERE.parents[1]/"manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201"
OF = "OrthoFinder-Phy"


def archive():
    sys.path.insert(0,str(STYLE))
    from build_iris_figures import checked_panel,SNAPSHOT
    from matched_comparator_scores import TABLES
    verify_table()
    m = checked_panel()
    old = load()
    if len(m)!=len(old) or set(t["label"] for t in m)!=set(old):
        raise ValueError("Comparator inventory changed")
    for method in m:
        for key,ep in TABLES.items():
            diag = method["diagnostics"][key]
            triple = (float(diag["precision"]),float(diag["recall"]),float(method["scores"][key]))
            if triple!=old[method["label"]][ENDPOINTS[NAMES.index(ep)]]:
                raise ValueError("Archived value changed")
    receipt = SOURCE.parent/"ledger.json"
    artifacts = []
    for r in read(receipt)["runs"]:
        infer = r["inference_accounting"]
        scoring = r["scoring_accounting"]
        payload = SOURCE.parent/r["receipt"]["path"]
        job = r["job"]
        success = infer["State"]=="COMPLETED" and infer["ExitCode"]=="0:0"
        note = "native completed"
        if job==24580:
            t = r["native_timing"]
            path = Path(t["path"])
            groups = json.loads(gzip.decompress(payload.read_bytes()))
            if (success or infer["ExitCode"]!="3:0" or digest(path)!=t["sha256"]
                    or not path.read_text().rstrip().endswith("Exit status: 0")
                    or len(groups["overlapping_members"])!=385):
                raise ValueError("Broccoli inference or overlap count changed")
            note = "native exit 0; partition-only gate failed; direct overlap rescoring"
        elif not success:
            raise ValueError("Unverified native run")
        if scoring and (scoring["ExitCode"]!="0:0" or scoring["State"]!="COMPLETED"):
            raise ValueError("Failed scoring")
        artifacts.append(dict(tool=r["method"],study=r["dataset"],job=job,
            scorer=r["scoring_job"],inference_accounting=infer["State"],resolution=note,
            receipt=r["receipt"]["path"],uncompressed_sha256=r["receipt"]["sha256"]))
    return old,artifacts,{p.name:digest(p) for p in (receipt,SNAPSHOT,SOURCE)}


def redistribution(diff):
    """Minimum total variation from uniform weights needed to erase a mean deficit."""
    if not diff:
        raise ValueError("Empty weights")
    w = [1/len(diff)]*len(diff)
    if fsum(diff)>=0:
        return 0.,w
    if max(diff)<0:
        return None,None
    recipient = diff.index(max(diff))
    # Largest improvement per unit moved is from the lowest difference to the highest.
    for i in sorted(range(len(diff)),key=diff.__getitem__):
        deficit = -fsum(a*b for a,b in zip(w,diff))
        if deficit<=0 or diff[i]==diff[recipient]:
            break
        take = min(w[i],deficit/(diff[recipient]-diff[i]))
        w[i] -= take
        w[recipient] += take
    if abs(fsum(a*b for a,b in zip(w,diff)))>1e-14 or abs(fsum(w)-1)>1e-14 or min(w)<0:
        raise ValueError("Tie construction failed")
    return fsum(abs(x-1/len(diff)) for x in w)/2,w


def reweight(panel):
    schemes = {"all":(1,1,1,1,1),"primary":(1,1,1,0,0),"dataset":(3,1,1,1,3)}
    for i,ep in enumerate(ENDPOINTS):
        schemes["omit_"+ep] = tuple(int(j!=i) for j in range(len(ENDPOINTS)))
    audit = aggregate(panel)
    methods = list(panel)
    for scheme,w in schemes.items():
        weighted = {m:fsum(panel[m][k][2]*a for k,a in zip(ENDPOINTS,w))/sum(w) for m in methods}
        ordinal = rankdata([-weighted[m] for m in methods],method="average")
        for i,m in enumerate(methods):
            if ordinal[i]!=rank(list(weighted.values()),weighted[m]):
                raise ValueError("Aggregate-order audit")
            if not scheme.startswith("omit_"):
                field = {"all":"mean_F1","primary":"primary_mean_F1","dataset":"dataset_balanced_F1"}[scheme]
                if not isclose(weighted[m],audit[m][field],rel_tol=0,abs_tol=1e-15):
                    raise ValueError("Unreproduced weighting")
            yield dict(scheme=scheme,method=m,f1=weighted[m],order_by_weighted_mean=ordinal[i],
                       vs_of=weighted[m]-weighted[OF])


def compare(sets):
    points,summary,weighted,robust = [],[],[],[]
    for label,panel in sets.items():
        weighted.extend(dict(panel=label,**row) for row in reweight(panel))
        agg = aggregate(panel)
        for ep in ENDPOINTS:
            methods = list(panel)
            order = rankdata([-panel[k][ep][2] for k in methods])
            for k,m in enumerate(methods):
                p,r,f = panel[m][ep]
                if order[k]!=agg[m][ep+"_rank"]:
                    raise ValueError("Endpoint ranks differ")
                points.append(dict(panel=label,method=m,endpoint=ep,precision=p,recall=r,f1=f,
                                   rank=order[k],frontier=agg[m][ep+"_PR_frontier"]))
        for m in panel:
            summary.append(dict(panel=label,method=m,**agg[m]))
            if not m.startswith("OrthoHMM2-"):
                if panel[m]!=sets["archive"][m]:
                    raise ValueError("Changed comparator")
                continue
            diff = [panel[m][k][2]-panel[OF][k][2] for k in ENDPOINTS]
            movement,w = redistribution(diff)
            robust.append(dict(panel=label,method=m,comparator=OF,min_mass_to_tie=movement,
                     **{k+"_difference":d for k,d in zip(ENDPOINTS,diff)},
                     **{k+"_weight":a for k,a in zip(ENDPOINTS,w or [None]*5)}))
    return dict(points=points,summary=summary,weighted=weighted,robust=robust)


def run(dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"recover"):
        old,artifacts,parents = archive()
        base = baseline_panel()
        proposed = compose(base,CHECKPOINTS["R134-supported"])
    with timed(clock,"compare"):
        results = compare(dict(archive=old,R002=base,R135=proposed))
        for k,values in dict(archive=artifacts,**results).items():
            table(dest/(k+".tsv"),values)
    write(dest/"verified.json",dict(dataset="panel",source=digest(__file__),job=os.environ["SLURM_JOB_ID"],
         clock=clock,parents=parents,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
