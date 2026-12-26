"""R449: replay R442 on the 105 already exposed standard simulation cases."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import os
import sys

import numpy as np

import contrast_transfer as proposal
from orthohmm import phylogeny_pipeline as pp
from common import REC,WORKING,PHY,digest,read,timed,write
from panel import rows
from report import table
from tree_experiment import isolated

trial = proposal.predecessor.search


def expected_cases():
    path = REC/"results/R133-dev"
    signed = read(path/"verified.json")
    if digest(path/"scores.tsv")!=signed["files"]["scores.tsv"]:
        raise ValueError("Unexpected R133 control")
    items = [((r["stage"],r["condition"],int(r["seed"])),tuple(int(r[k]) for k in ("tp","fp","fn")))
             for r in rows(path/"scores.tsv") if r["mode"]=="phy" and r["experiment"]=="few_and_unseen"]
    if len(dict(items))!=98 or len(items)!=98:
        raise ValueError("Wrong panel")
    return dict(items)


def legacy_view(d,can,scratch):
    # e5c-era rooted trees predate the conservative midpoint procedure.
    # Reconstruct R138 decisions in a short-lived view; don't edit the originals.
    base = d.out/PHY
    target = scratch/PHY
    (target/"checkpoints").mkdir(parents=True)
    (target/"gene_trees").mkdir()
    for f in ("alignments","candidate_fastas","species_tree.rooted.nwk"):
        (target/f).symlink_to(base/f)
    work = d.out/WORKING
    files = sorted(f.name for f in (d.root/"input").iterdir())
    species = pp._load_sequence_data(str(d.root/"input"),files)[1]
    config = pp.PhylogenyConfig(mode="reconcile",root_duplication_rule="species_overlap",
                    pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
    guide = base/"species_tree.rooted.nwk"
    sha = digest(guide)
    tree = pp.parse_species_tree(guide,files).tree
    groups = pp._read_clusters(work/"phylogeny_candidate_superfamilies.txt")
    families = [(f"Family{i:07d}",g) for i,g in enumerate(groups)]
    constraints = pp._local_constraints(families,read(work/"phylogeny_candidate_merges.json"))
    parts = [[d.ids[k] for k in g] for g in groups]
    if not np.array_equal(proposal.labels(parts,d.n),can):
        raise ValueError("Nonidentical family roster")
    for stem,genes in families:
        if not pp.family_requires_reconciliation(genes,species):
            continue
        raw = base/"gene_trees"/(stem+".raw.nwk")
        (target/"gene_trees"/raw.name).symlink_to(raw)
        rooted,_ = pp._choose_reconciliation(raw.read_text(),stem,genes,tree,
                         {k:species[k] for k in genes},config,True,False,constraints.get(stem,()))
        dest = target/"gene_trees"/(stem+".rooted.nwk")
        dest.write_text(rooted)
        write(target/"checkpoints"/(stem+".json"),dict(genes=genes,raw_tree_sha256=digest(raw),
                  rooted_tree_sha256=digest(dest),species_tree_sha256=sha))
    return SimpleNamespace(**{**vars(d),"out":scratch}),parts,species


def changes(folder,sp,h,can,g,native,dest):
    names = (folder/"out"/WORKING/"high_sensitivity_checkpoint"/"gene_names.txt").read_text().splitlines()
    ids = {x:i for i,x in enumerate(names)}
    d = SimpleNamespace(root=folder,out=folder/"out",sp=sp,ids=ids,names=names,n=len(names))
    lca = proposal.mapping(d)
    _,depth = proposal.predecessor.paths(d,lca)
    with TemporaryDirectory(dir=dest) as scratch:
        view,parts,species = legacy_view(d,can,Path(scratch))
        extra,trees,replayed,count = proposal.within(view,parts,species,h,g,native,lca,depth)
    proposal.predecessor.recipe.check(g,g,sp,native,native[:0],extra)
    return extra,dict(trees=trees,replayed=replayed,proposed=count,used_b=len(extra))


def run_case(stage,folder,row,expected,dest):
    name = f"{row['condition']}_{row['seed']}"
    key = (stage,row["condition"],int(row["seed"]))
    card = dict(stage=stage,condition=row["condition"],seed=row["seed"],case=name)
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,folder)
    record = read(folder/name/"phy.json")
    if "phy" not in arms:
        if key in expected or record["status"]=="complete" or not record["reason"]:
            raise ValueError("Changed failure status")
        return dict(**card,status=record["status"],reason=record["reason"]),None
    g,can,_,orig = arms["phy"]
    if isolated(pre,can,sp,1000):
        raise ValueError("Cannot bypass external channel")
    new,_ = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(g)
    added = trial.extra_pairs(len(sp),g,new,sp,np.arange(len(g)))
    native = np.sort(np.r_[orig,added])
    base = trial.summary(native,truth)
    if tuple(base[k] for k in ("tp","fp","fn"))!=expected.pop(key):
        raise ValueError("R133 mismatch")
    extra,meta = changes(folder/name/"phy",sp,h,can,new,native,dest)
    final = trial.summary(np.sort(np.r_[native,extra]),truth)
    np.savez_compressed(dest/(stage+"_"+name+".npz"),native=native,groups=new,extra=extra,sp=sp)
    return (dict(**card,status="complete",reason=None,**meta),
            dict(**card,**final,**{"d_"+k:final[k]-v for k,v in base.items()}))


def run(dest):
    seal = proposal.lock()
    expected = expected_cases()
    dest.mkdir()
    attempts,scores,clock = [],[],{}
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Unexposed data")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            case,score = run_case(stage,folder,row,expected,dest)
            attempts.append(case)
            if score is not None:
                scores.append(score)
    if expected or len(attempts)!=105 or len(scores)!=98:
        raise ValueError("Incomplete panel")
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(dataset="standard",job=os.environ["SLURM_JOB_ID"],clock=clock,
            code=digest(__file__),lock=seal,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
