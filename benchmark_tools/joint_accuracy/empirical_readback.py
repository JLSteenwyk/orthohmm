"""J033. Score reviewed, already-frozen forecasts with duplicate reference readers."""
import argparse
import gc
from itertools import product

import numpy as np

import empirical_archive as archive
import empirical_forecast as forecast
from empirical_forecast import registry,products
import empirical_changes as changes
from empirical_changes import metrics
from common import HERE,digest,frozen,read,task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table


INVENTORY = "J032_attempts"
ARMS = ("control","recovery","forecast")


def driver():
    return {**archive.driver(),**forecast.driver(),**code(__file__,changes)}


def pins():
    return {name:digest(HERE/name) for name in archive.INDEX}


def validate_index(seal,attempts,consent,folders):
    if (seal["permission"]!=consent or seal["attempts"]!=attempts
            or seal["index"]!=digest(registry.HERE/(INVENTORY+".json"))
            or seal["driver"]!=forecast.driver() or seal["source"]!=sources(folders)):
        raise ValueError("Incomplete or changed forecast inventory")


def sealed():
    modes,models,prior,consent = registry.authorize()
    root = base()
    index = root/INVENTORY
    seal = verify(index)
    attempts = read(registry.HERE/(INVENTORY+".json"))
    forecast.expected(modes,attempts)
    folders = {(ds,m):root/attempts[forecast.name(ds,m)] for ds,m in product(registry.ORDER,modes)}
    validate_index(seal,attempts,consent,list(folders.values()))
    for (ds,m),folder in folders.items():
        receipt = read(folder/"verified.json")
        if (receipt["dataset"]!=ds or receipt["mode"]!=m or receipt["driver"]!=forecast.driver()
                or receipt["choice"]!=models[m][0] or receipt["source"]!=prior
                or receipt["permission"]!=consent):
            raise ValueError("Unmatched sealed forecast")
    return folders,sources([index,*folders.values(),root/"J029-seal"])


def bind(ds,mode):
    folders,source = sealed()
    if (ds,mode) not in folders:
        raise ValueError("Forecast excluded")
    folder = folders[ds,mode]
    verify(folder)
    return folder,source


def reconstruct(dataset,original,folder,mode):
    before = products.load(original,mode)
    if dataset.names!=before.names or not np.array_equal(dataset.sp,before.source.sp):
        raise ValueError("Source indexing changed")
    with np.load(folder/"trace.npz",allow_pickle=False) as f:
        data = dict(f)
    groups,pairs,counts = products.verify.result(before.source,data)
    if counts!=read(folder/"verified.json")["counts"]:
        raise ValueError("Different intervention accounting")
    products.double_check(folder,before,groups,pairs)
    return groups,pairs,data["scope"],data["eligible"]


def index(rows):
    result = {r["endpoint"]:r for r in rows}
    if len(result)!=len(rows):
        raise ValueError("Repeated endpoint")
    return result


def evaluate(d,study,mode,original,folder,clock):
    ds = d.name
    with timed(clock,"reconstruct"):
        groups,pairs,scope,eligible = reconstruct(d,original,folder,mode)
    with timed(clock,"direct"):
        direct = changes.direct(study,mode,folder)
    with timed(clock,"forecast"):
        current,overlap,candidate = metrics.measure(d,study,groups,pairs,direct)
        targets = index(current)
    del pairs
    gc.collect()
    scores,genes,movement,reach = [],[],[],[]

    def save(arm,stats,annotations):
        scores.extend(dict(dataset=ds,mode=mode,arm=arm,**r) for r in stats)
        genes.extend(dict(dataset=ds,mode=mode,arm=arm,singletons=k,**r)
                     for k,r in annotations.items())
    for arm,source in (("control",frozen(ds,mode)),("recovery",original)):
        with timed(clock,arm+":reference"):
            archive.validate(ds,mode,arm,source)
            old_stats,old_genes,previous = archive.readback(ds,mode,arm,source,d,study)
            if set(old_genes)!=set(overlap) or set(previous)!=set(candidate):
                raise ValueError("Nonmatched scores")
            save(arm,old_stats,old_genes)
            controls = index(old_stats)
        if ds=="ygob":
            old = archive.fresh_verify.projected_groups(source,d.ids)
        for key,after in candidate.items():
            with timed(clock,arm+":"+key):
                tag = dict(dataset=ds,mode=mode,endpoint=key)
                before = previous[key]
                if key=="YGOB":
                    change = changes.pillar_changes(before,after,study.folder,d.names,old,groups)
                else:
                    change = after.change(before)
                row = changes.report(key,controls[key],targets[key],before,after,change)
                movement.append(dict(**tag,vs=arm,**row))
                if arm=="recovery":
                    if key=="YGOB":
                        possible = changes.pillar_potential(study.folder,d.names,old,scope,eligible)
                    else:
                        possible = changes.potential(before,scope,eligible)
                    reach.append(dict(**tag,**changes.reach(controls[key],possible,change)))
        del before,previous
        gc.collect()
    save("forecast",current,overlap)
    return dict(scores=scores,overlap=genes,changes=movement,reach=reach)


def run(dest,ds,mode):
    if task_cpus()!=1:
        raise ValueError("One thread per reference check")
    clock = {}
    with timed(clock,"forecast_inventory"):
        folder,source = bind(ds,mode)
        initial,inputs = driver(),pins()
        original,observed = forecast.checked_input(ds,mode)
        if original!=archive.recovery(ds,mode) or observed!=read(folder/"observed.json"):
            raise ValueError("Changed observed inputs")
    dest.mkdir()
    with timed(clock,"reference_files"):
        study = metrics.raw_score.Study(ds,original/"input",archive.raw_sources.roots()[ds])
        d = metrics.dataset(ds,study.owners)
    results = evaluate(d,study,mode,original,folder,clock)
    for key,rows in results.items():
        if rows:
            table(dest/(key+".tsv"),rows)
    if driver()!=initial or pins()!=inputs or (folder,source)!=bind(ds,mode):
        raise ValueError("Changed trial identity")
    finish(dest,clock,source,initial,dataset=ds,mode=mode,pins=inputs,trial=folder.name,
           reference_files=study.manifest,proteomes=study.input_sha)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output")
    ap.add_argument("dataset",choices=registry.ORDER)
    ap.add_argument("mode",choices=("seq","phy"))
    args = ap.parse_args()
    run(base()/args.output,args.dataset,args.mode)
