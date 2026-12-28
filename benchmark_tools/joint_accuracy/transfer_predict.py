"""J017. Run a single selected treatment; only observed CLI products are read."""
import argparse
from pathlib import Path
import shutil

import numpy as np

import transfer_logic as logic
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
import freeze_development as frozen
import stress_history as stress
import remote_cases as remote

REG = frozen.registry


def replay(root,key,view,record,d,fields):
    mode = record["mode"]
    stage = record["stage"]
    if stage=="J006":
        old = logic.boundary.design(root/f"J004-{key}",key,view,mode)
    elif stage=="J010":
        old = logic.ancestry.load_design(root/f"J008b-{key}",key,view,mode)
    else:
        old = remote.design(root/f"J013b-{key}",key,view,mode)
    logic.replay(d,old,len(fields))


def driver():
    return {**logic.driver(),**code(__file__,frozen,remote)}


def forecast(folder,dest,key,view,settings,threads,clock,check_d=False):
    record,model,fields = settings
    mode = record["mode"]
    filenames = logic.inputs(folder,mode)
    with timed(clock,view+":features"):
        d,cost = logic.design(folder,key,view,record,threads)
    if check_d:
        with timed(clock,view+":replay"):
            replay(base(),key,view,record,d,fields)
    with timed(clock,view+":apply"):
        arrays,stats = logic.evaluate(d,record,model,fields)
    if not check_d:
        with timed(clock,view+":seal"):
            np.savez_compressed(dest/(view+".npz"),**arrays)
    if filenames!=logic.inputs(folder,mode):
        raise ValueError("Changed inference products during transfer")
    return dict(key=key,view=view,mode=mode,**cost,**stats),filenames


def run(dest,selection,modelname,key,mode):
    is_d = key in REG.DEV
    if (not is_d and key not in stress.KEYS) or task_cpus()!=2 or Path(modelname).name!=modelname:
        raise ValueError("Unregistered trial or resource budget")
    root = base()
    family,views = ("J002",REG.VIEWS) if is_d else ("J016",("stress",))
    src,lock = root/f"{family}-{key}",root/modelname
    if (not (src/"verified.json").is_file() or shutil.disk_usage(root).free<200*1024**3):
        raise ValueError("Missing control or storage")
    evidence = sources([src,lock])
    cpus = logic.jr.cli.sim.pin_cores(2)
    logic.jr.identities()
    settings = frozen.load(lock,selection,mode)
    before = driver()
    dest.mkdir()
    rows,visible,clock = [],{},{}
    for v in views:
        folder = src/f"{v}-{mode}-R138"
        row,visible[v] = forecast(folder,dest,key,v,settings,2,clock,is_d)
        rows.append(row)
    if (sources([src,lock])!=evidence or before!=driver()
            or verify(lock)["mode"]!=mode or settings[0]["mode"]!=mode):
        raise ValueError("Changed source or treatment")
    table(dest/"effort.tsv",rows)
    finish(dest,clock,evidence,before,cpus=cpus,mode=mode,key=key,replay=is_d,
           choice=settings[0],observed=visible)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("selection")
    p.add_argument("model")
    p.add_argument("key",choices=REG.DEV+stress.KEYS)
    p.add_argument("mode",choices=REG.MODES)
    arg = p.parse_args()
    run(base()/arg.output,arg.selection,arg.model,arg.key,arg.mode)
