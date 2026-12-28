"""J007. Measure representational ceilings and assign errors to recorded events."""
import argparse
import numpy as np

from common import timed
from joint_evidence import base,code,finish,sources
import joint_effects as effects
from report import table
from witness_extract import MODES
import ancestry_cases as data


def classify(obs):
    d = obs.design
    probe = effects.Counter(obs)
    stamp = dict(key=d.key,mode=d.mode,view=d.view)
    groups = data.strata(d)
    truth = effects.member(d.code(),obs.truth)
    prior = d.called
    details = []
    for label in np.unique(groups):
        take = groups==label
        details.append(dict(**stamp,kind=label,n=int(take.sum()),
                       tp=int(sum(take&prior&truth)),fp=int(sum(take&prior&~truth)),
                       fn=int(sum(take&~prior&truth)),tn=int(sum(take&~prior&~truth)),
                       cut=int(sum(take&~prior&np.isin(groups,["speciation","uncertain","bypass"])))))
    outside = {k:probe.base[k]-sum(r[k] for r in details) for k in ("tp","fp","fn")}
    if min(outside.values())<0:
        raise ValueError("Invalid event totals")
    details.append(dict(**stamp,kind="outside",n=None,**outside,tn=None,cut=None))
    ceiling = []
    for scope in ("base","linked"):
        take = d.domain(scope)
        eligible = int(take.sum())
        rel = int(sum(take&~prior&truth))
        false = int(sum(take&prior&~truth))
        perfect = effects.metrics(probe.base["tp"]+rel,probe.base["fp"]-false,probe.base["fn"]-rel)
        ceiling.append(dict(**stamp,scope=scope,pairs=eligible,**probe.base,
                  possible_add_tp=rel,possible_cut_fp=false,outside_fn=perfect["fn"],
                  outside_fp=perfect["fp"],ceiling_p=perfect["precision"],ceiling_r=perfect["recall"],
                  ceiling_f1=perfect["f1"]))
    if (ceiling[1]["outside_fn"]!=outside["fn"] or ceiling[1]["outside_fp"]!=outside["fp"] or
            any(ceiling[0][k]>ceiling[1][k] for k in ("pairs","possible_add_tp","possible_cut_fp"))):
        raise ValueError("Inconsistent ceilings")
    return details,ceiling


def run(dest,keys):
    root = base()
    dest.mkdir()
    driver = code(__file__,data,effects)
    inputs = data.paths(root,keys)
    source = sources(inputs)
    clock,events,bounds = {},[],[]
    for key in keys:
        for mode in MODES:
            with timed(clock,f"{key}-{mode}"):
                for obs in data.cases(root,key,mode):
                    rows,summary = classify(obs)
                    events.extend(rows)
                    bounds.extend(summary)
    if driver!=code(__file__,data,effects) or source!=sources(inputs):
        raise ValueError("Changed source")
    table(dest/"events.tsv",events)
    table(dest/"ceiling.tsv",bounds)
    finish(dest,clock,source,driver,keys=keys)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("keys",nargs="+",choices=data.DEV)
    args = parser.parse_args()
    run(base()/args.output,args.keys)
