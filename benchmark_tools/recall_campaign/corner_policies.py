"""R270. Support for additional within-group calls at resolved species splits."""
import os
import sys
import time

import numpy as np

import orthohmm.orthohmm
import leidenalg._c_leiden
from common import HERE,REC,digest,timed,write,read
from cross_corners import binary_cuts
from reference import Dataset
from report import table
from panel import rows
from scores import Outcome,group_stats,fragmentation
from screen_combine import cache
from screen_graft import mapping,Phylo,ancestral_table,canonical_species_name
from screen_inparalogs import addition
from screen_islands import controls
from stress_cli import validate


def identity(row):
    return tuple(sorted((tuple(np.flatnonzero(row<0)),tuple(np.flatnonzero(row>0)))))


def replicated(tree,replicates):
    """Same two daughter taxa sets required; left/right labels are arbitrary."""
    unique = [{identity(row) for row in cuts if row.any()} for cuts in replicates]
    return np.array([sum(identity(row) in old for old in unique) for row in tree],np.int32)


def support(d):
    folder = REC/f"results/R259-{d.name}"
    stamp = read(folder/"verified.json")["files"]
    names = {}
    for path in (d.root/"input").iterdir():
        with path.open() as f:
            gene = next(r for r in f if r.startswith(">"))[1:].split()[0]
        names[int(d.sp[d.ids[gene]])] = canonical_species_name(path.name)
    cuts = binary_cuts(mapping(d),len(names))
    reps = []
    for j in range(8):
        file = folder/f"d{j}.nwk"
        if digest(file)!=stamp[file.name]:
            raise ValueError("Changed marker deletion")
        tree = Phylo.read(file,"newick")
        reps.append(binary_cuts(ancestral_table(tree,names),len(names)))
    return replicated(cuts,reps)


def patterns(f,v):
    direct,same,external,recip,triangle,diff,counter,oriented,outside = v.T
    seed = f["seed"]
    stable = f["separate"]
    clean = counter==0
    consistent = (same>diff)&clean
    shared = consistent&(recip>0)
    two = (f["paths"]>=2)&(2*f["paths"]>=f["possible"])
    dense = (f["density"]>=.9)&(f["paths"]>0)
    pure = f["clean_paths"]>0
    yield "reciprocal",seed
    yield "seed_clean",seed&clean
    yield "seed_consistent",seed&consistent
    yield "seed_shared",seed&shared
    yield "seed_external",seed&clean&(triangle>0)
    yield "seed_dense",seed&dense
    yield "seed_pure",seed&pure
    yield "seed_parallel",seed&two
    yield "near_complete",dense&clean
    yield "separate",stable
    yield "path",pure&clean
    yield "coherent",two&consistent
    yield "disjoint",stable&consistent
    yield "leader",(direct>0)&two&consistent
    yield "extended",seed&shared|dense&shared
    yield "linked",seed&shared|pure&(direct>0)&consistent
    yield "edges",seed&shared|(direct>0)&two&shared


def policies(mode,data,frequencies=None):
    f,v = data["events"],data["votes"]
    if np.any(f["seed"]&(v[:,0]!=2)):
        raise ValueError("HMM seed disagreement")
    for name,use in patterns(f,v):
        for cutoff in ((0,6,8) if frequencies is not None else (0,)):
            ok = frequencies[f["lca"]]>=cutoff if cutoff else np.ones(len(f),bool)
            for prefix,take in (("alone",use),("plus",use|f["separate"])):
                if prefix=="plus" and name=="separate":
                    continue
                yield f"{mode}_{cutoff}_{prefix}_{name}",f["key"][take&ok]


def additional(d):
    freq = support(d)
    for k in ("native","strong","unique"):
        data = cache(d,"R269",k)
        f = data["events"]
        yield k+"_control_all",f["key"]
        if k=="native":
            yield k+"_control_separate",f["key"][f["separate"]]
        else:
            yield from policies(k,data,freq)


def verify(dest):
    controls = {k+"_control_all":(k,"all") for k in ("native","strong","unique")}
    controls["native_control_separate"] = ("native","separate")
    for mode in ("strong","unique"):
        controls[mode+"_0_alone_reciprocal"] = (mode,"seeds")
    old = {(r["mode"],r["scope"],r["endpoint"]):r for r in rows(HERE/"R269_capacity.tsv")}
    checked = 0
    for r in rows(dest/"scores.tsv"):
        if r["experiment"] not in controls:
            continue
        before = old[(*controls[r["experiment"]],r["endpoint"])]
        if (r["extra_pairs"]!=before["n"] or
                any(r[k]!=before[k] for k in ("tp","fp","fn","precision","recall","f1"))):
            raise ValueError("Incorrect control")
        checked += 1
    if checked!=3*len(controls):
        raise ValueError("Missing controls")


def run(d,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        if d.name!="qfo":
            raise ValueError("Native QfO pairs only")
        old = controls(d)[-1]["phy"]
        source = cache(d,"R135","phy")
        g,keys = source["groups"],source["keys"]
        stats = group_stats(g,d.sp)
        baseline = [Outcome(r,pairs=keys) for r in d.refs]
        pieces = [fragmentation(r,g) for r in d.refs]
    out = []
    with timed(clock,"screen"):
        for tag,extra in additional(d):
            t = time.monotonic(),time.process_time()
            if (np.any(np.diff(extra)<=0) or np.any(g[extra//len(g)]!=g[extra%len(g)])):
                raise ValueError("Wrong internal call")
            for ref,control,previous,info in zip(d.refs,old,baseline,pieces):
                result = addition(ref,previous,extra)
                change = result.change(previous)
                out.append(dict(mode="phy",experiment=tag,endpoint=ref.name,**result.summary,
                    **result.change(control),native=len(keys)+len(extra),extra_pairs=len(extra),
                    **stats,**info,**{"vs_selected_"+k:v for k,v in change.items()},
                    wall_s=time.monotonic()-t[0],cpu_s=time.process_time()-t[1]))
        table(dest/"scores.tsv",out)
        verify(dest)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
