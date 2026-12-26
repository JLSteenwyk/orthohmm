"""R559. Apply the same R546 protections in the disjoint above-cap stratum."""
import os
import sys
import numpy as np

from common import REC, digest, read, timed, write
import context_score as scoring
import giant_replay as replay
from reference import Dataset
from screen_combine import cache


def single(regime,attributes):
    if np.any((regime!=0)&(regime!=1)):
        raise ValueError("Wrong tree regime")
    a,b,layers = attributes
    if set(layers[0])!={"combined","small","large"}:
        raise ValueError("Missing R546 control")
    if layers[0]["large"].any() or not np.array_equal(layers[0]["combined"],layers[0]["small"]):
        raise ValueError("Cannot combine unequal strata")
    return a,b,[{"forest":layers[0]["combined"]},*layers[1:]]


def run(ds,dest):
    replay.gt.ct.ft.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = replay.gt.ct.scope.ContextInput(ds)
        ctx,old,stamp = replay.gt.roster(d)
        folder = REC/f"results/R558-{ds}"
        record = read(folder/"verified.json")
        parts,_ = replay.schedule(ctx,"full")
        if (record["dataset"]!=ds or record["role"]!="full" or record["roster"]!=stamp
                or record["code"]!=digest(replay.__file__)
                or record["replay"]!=digest(scoring.evidence.__file__)
                or record["sources"]!={k:digest(REC/f"results/{k}-{ds}/verified.json") for k,_ in parts}
                or any(digest(folder/k)!=sha for k,sha in record["files"].items())):
            raise ValueError("Unverified diagnostic")
        state = cache(d,"R558","state")
        prior,nominees,tag = scoring.sources(d)
        if any(not np.array_equal(old[k],prior[k]) for k in ("keys","groups")):
            raise ValueError("Different prior")
    with timed(clock,"projection"):
        masks = scoring.masks(ctx,state,old["groups"],cache(d,"R201","prior"),nominees)
        proposal = scoring.proposals(state,old["groups"],single(ctx["regime"],masks))
    with timed(clock,"assessment"):
        reference = Dataset(ds)
        if reference.ids!=d.ids or not np.array_equal(reference.sp,d.sp):
            raise ValueError("Different inputs")
        before = scoring.controls(reference)[-1]["phy"]
        scoring.score(reference,dest,old,before,proposal)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          nomination=tag,roster=stamp,source=digest(folder/"verified.json"),code=digest(__file__),
          rules=digest(scoring.__file__),leaders=digest(REC/f"results/R201-{ds}/prior.npz"),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
