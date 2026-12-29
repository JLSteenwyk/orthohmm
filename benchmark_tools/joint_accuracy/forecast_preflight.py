"""J031b. Compare 4-core CLI-to-products replay to the frozen 1-core D/U records."""
import argparse

import empirical_forecast as forecast
from common import digest,task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table

CONTEXTS = (("D0","intact"),("D7","both"),("U0","stress"),("U7","stress"))
audit = forecast.replay.audit


def driver():
    return {**forecast.driver(),**code(__file__)}


def run(dest,mode):
    if task_cpus()!=4:
        raise ValueError("Require four physical cores")
    cpus = forecast.jr.cli.sim.pin_cores(4)
    root = base()
    source = root/f"J031-{mode}"
    files = [source,*forecast.replay.paths(root,mode)]
    initial,inputs = driver(),sources(files)
    meta = verify(source)
    if (meta["driver"]!=forecast.replay.driver() or meta["source"]!=sources(files[1:])):
        raise ValueError("Different single-thread product checks")
    forecast.jr.identities()
    record = audit.replay.lock.choice(root,mode)
    held = audit.replay.mix.folds(root,mode)
    clock,rows = {},[]
    dest.mkdir()
    for key,view in CONTEXTS:
        expected, = [r for r in tab(source/"products.tsv") if r["key"]==key and r["view"]==view]
        src = audit.folder_for(root,mode,key,view)
        settings = audit.replay.deployment(held[key],record)
        trial = dest/key
        trial.mkdir()
        effort = {}
        with timed(clock,key):
            counts = forecast.predict(src,trial,settings,4,effort)
        if (any(int(expected[k])!=v for k,v in counts.items()) or
                digest(trial/"groups.txt")!=expected["groups_sha"] or
                mode=="phy" and digest(trial/"pairs.tsv")!=expected["pairs_sha"]):
            raise ValueError("Divergent product with four workers")
        clock.update({key+":"+k:v for k,v in effort.items()})
        rows.append(dict(key=key,view=view,mode=mode,trace=digest(trial/"trace.npz"),
                 groups=expected["groups_sha"],pairs=expected["pairs_sha"],**counts))
    if driver()!=initial or inputs!=sources(files):
        raise ValueError("Preflight evidence drift")
    table(dest/"preflight.tsv",rows)
    finish(dest,clock,inputs,initial,cpus=cpus,choice=record)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("mode",choices=("seq","phy"))
    args = p.parse_args()
    run(base()/args.output,args.mode)
