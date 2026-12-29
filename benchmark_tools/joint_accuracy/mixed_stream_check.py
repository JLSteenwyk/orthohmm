"""J029. Verify unchanged predictions from observed inputs across all held development folds."""
import argparse
import numpy as np

from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
import mixed_replay as replay
import mixed_stream as stream

cases = replay.cases
jr = stream.logic.jr


def driver():
    return {**replay.driver(),**stream.driver(),**code(__file__)}


def identical(before,after):
    if set(before)!=set(after):
        raise ValueError("Incomplete result")
    for k,value in before.items():
        if not np.array_equal(value,after[k]):
            raise ValueError(f"Batch difference in {k}")


def compare(folder,settings,d,limit):
    reference,stats = replay.app.evaluate(d,settings)
    state = stream.prepare(folder,d.mode,1)
    identical(vars(d.scopes),vars(state.part))
    identical({"source":d.source},{"source":state.obs.source})
    def compare_rows(sl,section,z,p,events):
        if not np.array_equal(z,d.z[sl]):
            raise ValueError("Pre-intervention design changed")
    arrays,observed = stream.predict(state,settings,limit,compare_rows)
    identical(reference,arrays)
    if any(v!=observed[k] for k,v in stats.items()):
        raise ValueError("Different proposal counts")
    return dict(**observed,added=len(arrays["added"]),dropped=len(arrays["dropped"]))


def paths(root,mode):
    return (replay.evidence(root,mode)+[root/f"J024-replay-{mode}"]+
            [root/f"J017-replay-{mode}-{key}" for key in cases.D]+
            [root/f"J020-{key}" for key in cases.U])


def folder_for(root,mode,key,view):
    if key in cases.D:
        path = root/f"J002-{key}/{view}-{mode}-R138"
        before = verify(root/f"J017-replay-{mode}-{key}")["observed"][view]
    elif key in cases.U:
        path = root/f"J016-{key}/stress-{mode}-R138"
        before = verify(root/f"J020-{key}")["observed"][mode]
    else:
        raise ValueError("Not a development history")
    if view not in cases.views(key) or before!=stream.logic.inputs(path,mode):
        raise ValueError("Archived observations differ")
    return path


def run(dest,mode):
    if task_cpus()!=1 or mode not in cases.MODES:
        raise ValueError("Requires one CPU and a registered mode")
    root = base()
    initial,inputs = driver(),sources(paths(root,mode))
    prior = verify(root/f"J024-replay-{mode}")
    registered = replay.lock.choice(root,mode)
    if (prior["source"]!=sources(replay.evidence(root,mode)) or prior["driver"]!=replay.driver()
            or prior["choice"]!=registered):
        raise ValueError("Unverified deployment replay")
    jr.identities()
    cpus = jr.cli.sim.pin_cores(1)
    folds = replay.mix.folds(root,mode)
    dest.mkdir()
    clock,rows = {},[]
    for i,k in enumerate(cases.KEYS):
        with timed(clock,k):
            settings = replay.deployment(folds[k],registered)
            limit = (1319,3701,7717,120119)[i%4]
            for view in cases.views(k):
                folder = folder_for(root,mode,k,view)
                d = cases.design(root,k,view,mode)
                record = compare(folder,settings,d,limit)
                rows.append(dict(key=k,mode=mode,view=view,limit=limit,**record))
    if len(rows)!=40 or sources(paths(root,mode))!=inputs or initial!=driver():
        raise ValueError("Changed evidence or partial run")
    table(dest/"replay.tsv",rows)
    finish(dest,clock,inputs,initial,choice=registered,cpus=cpus)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("mode",choices=cases.MODES)
    x = p.parse_args()
    run(base()/x.output,x.mode)
