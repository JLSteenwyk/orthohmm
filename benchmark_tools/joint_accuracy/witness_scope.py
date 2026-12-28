"""J004. Scope ceiling is diagnostic only: independently score every eligible edge."""
import argparse
import numpy as np

from common import timed
from joint_evidence import base,code,finish,sources
import joint_effects as effects
from report import table
import witness_cases as data
from witness_extract import MODES
import witness_project as project


def summary(dest,keys):
    dest.mkdir()
    rows,clock = [],{}
    root = base()
    inputs = data.paths(root,keys)
    source = sources(inputs)
    driver = code(__file__,data,effects,project)
    for key in keys:
        for mode in MODES:
            with timed(clock,f"{key}-{mode}"):
                for obs in data.cases(root,key,mode,full=True):
                    count = effects.Counter(obs)
                    d = obs.design
                    nochange = next(project.project(d,np.zeros(len(d.tasks.x)),[(0.,0.)]))
                    r = count.score(nochange,check=True)
                    if (any(r[k]!=v for k,v in count.base.items()) or
                            any(r[k] for k in ("lost_tp","removed_fp","added_tp","added_fp"))):
                        raise ValueError("No-change gate failed")
                    rows.append(dict(key=key,view=d.view,mode=mode,**count.scope_limits()))
    if driver!=code(__file__,data,effects,project) or sources(inputs)!=source:
        raise ValueError("Source drift")
    table(dest/"ceiling.tsv",rows)
    finish(dest,clock,source,driver,keys=keys)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("keys",nargs="+",choices=data.DEV)
    args = parser.parse_args()
    summary(base()/args.output,args.keys)
