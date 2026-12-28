"""J004. Export candidate boundaries and unlabeled evidence from one history."""
import argparse
from pathlib import Path

import numpy as np

from common import WORKING, digest, read, timed
from joint_evidence import base, code, finish, sources, verify
import joint_scores as scoring
from report import table
import witness_graph as graph
import witness_features as evidence


MODES = ("seq","phy")
VIEWS = ("intact","loss","dropout","both")


def driver():
    return code(__file__,graph,evidence,scoring)


def observed_inputs(root,mode):
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    files = [cp/f"{q}.npy" for q in ("hit_queries","hit_targets","hit_scores","gene_to_species")]
    files += [cp/"gene_names.txt",root/"out/orthohmm_orthogroups.txt"]
    if mode=="phy":
        files.append(root/"out"/WORKING/"phylogeny_candidate_superfamilies.txt")
    return {str(p.relative_to(root)):digest(p) for p in files+sorted((root/"input").iterdir())}


def from_output(obs):
    h,g = obs.graph,obs.group
    sets,p = graph.boundaries(obs)
    tasks = graph.blocks(sets,p,h.species)
    bg = evidence.anchors(h,g)
    z = evidence.features(h,bg,g,tasks.x,tasks.y)
    if not np.isfinite(z).all() or not np.array_equal(
            z,evidence.features(h,bg,g,tasks.y,tasks.x)):
        raise ValueError("Non-finite or asymmetric evidence")
    inside = tasks.left==tasks.right
    lengths = np.diff(tasks.start)
    record = dict(genes=len(g),groups=len(sets),atoms=len(set(obs.atom)),splittable=int(sum(inside)),
           joined_candidates=int(sum(~inside)),large=sum(len(v)>graph.LIMIT for v in sets),
           protected=len(sets)-int(sum(inside)),in_edges=int(sum(lengths[inside])),
           out_edges=int(sum(lengths[~inside])),anchors=int(sum(bg.singletons)),
           diag_missing=int(sum(h.diag==0)))
    fields = dict(**vars(tasks),group=g,atom=obs.atom,sp=h.species,z=z)
    return fields,record


def compute(folder,mode):
    return from_output(graph.load_observed(folder,mode))


def run(dest,src):
    before = driver()
    source = sources([src])
    seal = verify(src)
    key = seal["spec"]["key"]
    if not key.startswith("D"):
        raise ValueError("Development only")
    dest.mkdir()
    clock,observed,rows = {},{},[]
    for view in VIEWS:
        checks = {r["mode"]:r for r in scoring.tab(src/f"{view}.tsv") if r["arm"]=="R138"}
        for mode in MODES:
            name = f"{view}-{mode}"
            root = src/f"{name}-R138"
            row = checks[mode]
            if (row["view"]!=view or row["receipt"]!=digest(root/"status.json") or
                    row["command"]!=digest(root/"command.json")):
                raise ValueError("Prediction arm changed")
            if read(root/"status.json")["status"]!="complete":
                raise ValueError(f"Unavailable baseline: {name}")
            if row["audit"]!=digest(root/"audit.json"):
                raise ValueError("Different audit")
            files = observed_inputs(root,mode)
            checked = read(root/"audit.json")["outputs"]
            if any(checked.get(Path(k).name,v)!=v for k,v in files.items()):
                raise ValueError("Different scorer inputs")
            observed[name] = files
            with timed(clock,name):
                arrays,count = compute(root,mode)
                np.savez_compressed(dest/f"{name}.npz",**arrays)
            rows.append(dict(key=key,view=view,mode=mode,**count))
    if before!=driver() or source!=sources([src]):
        raise ValueError("Inputs changed during execution")
    table(dest/"eligibility.tsv",rows)
    finish(dest,clock,source,before,observed=observed,columns=evidence.FIELDS,key=key)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("inference")
    arg = parser.parse_args()
    run(base()/arg.output,base()/arg.inference)
