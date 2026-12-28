"""J012/J013. Audit against all-pairs evidence only after proposals have been sealed."""
import argparse
import numpy as np

from common import WORKING,timed
from joint_evidence import base,code,finish,sources,verify
from joint_effects import member
from report import table
from witness_extract import MODES
import ancestry_cases as prior
import remote_cases as data
import remote_screen as screen
import search_replay as replay


def verify_scores(codes,raw,positive,positions,remap,matrix,signature):
    q,t = divmod(codes,len(remap))
    x,y = remap[q],remap[t]
    if (not np.array_equal(raw,matrix[positions[x],positions[y]]) or
            not np.array_equal(positive,signature[x,y]==len(replay.THRESHOLDS))):
        raise ValueError("Does not reproduce exhaustive HMM evidence")


def reach(obs,labels,nominations):
    d = obs.design
    n = len(labels)
    base_block = d.scopes.local
    missing = np.setdiff1d(obs.truth,obs.calls,assume_unique=True)
    a,b = divmod(missing,n)
    inside = (base_block[a]==base_block[b])&d.scopes.local_ok[base_block[a]]
    enlarged = (labels[a]==labels[b])&(np.bincount(labels)[labels[a]]<=screen.LIMIT)
    if (inside&~enlarged).any():
        raise ValueError("Lost old scope")
    genes = np.asarray([obs.case.origins[k] for k in obs.names])
    i,j = divmod(nominations,n)
    across = d.sp[i]!=d.sp[j]
    locus = genes[i,0]==genes[j,0]
    ancestor = locus&(genes[i,1]!=genes[j,1])
    direct = member(nominations,obs.truth)
    opportunity = member(nominations,missing)
    return dict(missed=len(missing),old=int(inside.sum()),outside=int((~inside).sum()),
                 additional=int((enlarged&~inside).sum()),unreached=int((~enlarged).sum()),
                 same_species=int((~across).sum()),unrelated=int((across&~locus).sum()),
                 ancestral=int((across&ancestor).sum()),recent=int((across&locus&~ancestor&~direct).sum()),
                 direct_true=int(direct.sum()),direct_missed=int(opportunity.sum()))


def assess(root,key,mode,out):
    path = root/f"J011-{key}"
    seal = verify(path)
    if (seal["driver"]!=replay.driver() or seal["source"]!=sources(prior.paths(root,[key])[:2])
            or tuple(seal["thresholds"])!=replay.THRESHOLDS):
        raise ValueError("Unverified diagnostic control")
    matrix = np.load(path/"raw.npy",allow_pickle=False,mmap_mode="r")
    verify(root/f"J012b-{key}")
    for obs in data.cases(root,key,mode):
        view = obs.design.view
        stem = f"{view}-{mode}.npz"
        cp = root/f"J002-{key}"/f"{view}-seq-R138/out"/WORKING/"high_sensitivity_checkpoint"
        ids = {g:i for i,g in enumerate((cp/"gene_names.txt").read_text().splitlines())}
        remap = np.array([ids[g] for g in obs.names])
        if sorted(remap)!=list(range(len(ids))):
            raise ValueError("Missing proteins in exhaustive check")
        with np.load(path/f"{view}.npz",allow_pickle=False) as f:
            args = (f["index"],remap,matrix,f["significance"])
        with np.load(root/f"J013b-{key}"/stem,allow_pickle=False) as f:
            verify_scores(f["additional"],f["raw"],f["significant"],*args)
        with np.load(root/f"J012b-{key}"/stem,allow_pickle=False) as f:
            verify_scores(f["pairs"],f["raw"],f["significant"],*args)
            for recipe in screen.RECIPES:
                which = screen.name(recipe)
                labels = f[which+"_labels"]
                if recipe==screen.PRIMARY and not np.array_equal(labels,obs.design.scopes.wide):
                    raise ValueError("The main search changed")
                report = reach(obs,labels,f[which+"_kept"])
                out.append(dict(key=key,view=view,mode=mode,recipe=which,scale=obs.rates["rate"],
                           taxa=obs.rates["taxa"],**report))


def run(dest,keys):
    root = base()
    inputs = data.paths(root,keys)+[root/f"J011-{key}" for key in keys]
    source = sources(inputs)
    before = code(__file__,data,prior,replay,screen)
    clock,out = {},[]
    dest.mkdir()
    for key in keys:
        for mode in MODES:
            with timed(clock,f"{key}-{mode}"):
                assess(root,key,mode,out)
    if before!=code(__file__,data,prior,replay,screen) or source!=sources(inputs):
        raise ValueError("Changed evidence")
    table(dest/"reach.tsv",out)
    finish(dest,clock,source,before,keys=keys)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("keys",nargs="+",choices=prior.DEV)
    args = parser.parse_args()
    run(base()/args.output,args.keys)
