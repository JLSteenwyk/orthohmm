"""R289. Species-tree-only counterfactual on exposed cohorts with masked markers."""
import os
import shutil
import sys
from unittest.mock import patch

import dendropy

from common import ARCHIVE,REC,PHY,read,write,digest,timed,task_cpus
from marker_reach import locate,load,pipeline,validate
from panel import rows
from partial_child import select
from partial_review import source,topology,rooted_taxa
from report import table

SHARDS = 4


def estimate(files,seqs,species,families,taxa,markers,dest,cpu):
    cfg = pipeline.PhylogenyConfig(mode="reconcile",species_tree_rooting="min_variance",
               root_duplication_rule="species_overlap",pair_orthology_rule="positive_paralogy")
    def choose(records,owners,sequences,expected):
        return select(markers,records,owners,expected)
    with patch.object(pipeline,"select_species_tree_families",choose):
        result,stats = pipeline._infer_species_tree(families,seqs,species,files,cfg,dest,cpu)
    if (stats["families"]!=len(markers) or stats["checkpoint_hit"]
            or set(result.taxa)!=set(taxa)):
        raise ValueError("Invalid estimate")
    return result.path


def pruned(original,taxa,dest):
    tree = dendropy.Tree.get(path=str(original),schema="newick",preserve_underscores=True)
    if not set(taxa)<={leaf.taxon.label for leaf in tree.leaf_node_iter()}:
        raise ValueError("Assessed taxa not in truth")
    tree.retain_taxa_with_labels(taxa)
    tree.write(path=str(dest),schema="newick",unquoted_underscores=True)
    if rooted_taxa(dest)!=set(taxa):
        raise ValueError("Pruning changed tree membership")
    return dest


def truth_path(record):
    stage = record["stage"]
    label = record["condition"]
    parent = "baseline" if label in {"missing20","uneven_taxa","taxon_count_control"} else label
    folder = (ARCHIVE/"benchmarks/work/publication_variable_simulation_panel_v2"
              if stage=="dev" else REC/"simulation"/stage)
    key = parent+"_"+record["seed"]
    original = folder/"native"/key/"T/ExtantTree.nwk"
    truth = read(folder/"prepared"/key/"truth.json")
    sha, = (r["sha256"] for r in truth["inputs"] if r["path"]=="T/ExtantTree.nwk")
    if digest(original)!=sha:
        raise ValueError("Wrong reference tree")
    return original


def evaluate(parent,r,folder,clock):
    stage,name = r["stage"],r["case"]
    root,status = locate(stage,name)
    work = folder/name
    work.mkdir()
    output = []
    with timed(clock,"input_"+name):
        files,seqs,species,families,taxa,_,_,_,stamp = load(root)
        path = parent/(name+".json")
        if stamp!=r["source"] or digest(path)!=r["marker_list"] or status["status"]!=r["status"]:
            raise ValueError("Different panel")
    estimates = {}
    if r["status"]=="complete":
        estimates["strict"] = root/"out"/PHY/"species_tree.rooted.nwk"
    if r["admissible"]=="True":
        with timed(clock,"estimate_"+name):
            if stage=="copy_challenge":
                # A rerun of R267 on identical inputs would not provide independent evidence.
                prior, = (REC/"results").glob("R267-p?/"+name)
                proof, = (REC/"results").glob("R268-p"+prior.parent.name[-1]+"/trees.tsv")
                source(proof.parent)
                exact, = (v for v in rows(proof) if v["case"]==name)
                ref = prior/"out"/PHY/"species_tree.rooted.nwk"
                if (digest(ref)!=exact["estimated_tree"] or
                        read(prior.parent/(name+".markers.json"))!=read(path)):
                    raise ValueError("Changed R267")
                estimates["mask"] = ref
            else:
                estimates["mask"] = estimate(files,seqs,species,families,taxa,read(path),work,task_cpus())
    with timed(clock,"evaluate_"+name):
        if estimates:
            raw = truth_path(r)
            truth = pruned(raw,taxa,work/"truth.nwk")
            for treatment,tree in estimates.items():
                output.append(dict(stage=stage,case=name,condition=r["condition"],seed=r["seed"],
                    status=r["status"],rescue=r["rescue"],method=treatment,source=digest(raw),
                    **topology(truth,tree)))
    return output


def run(dest,index):
    validate()
    parent = REC/"results/R288-exposed"
    source(parent)
    if not 0<=index<SHARDS:
        raise ValueError("Invalid shard")
    dest.mkdir()
    records = list(rows(parent/"reach.tsv"))[index::SHARDS]
    results,clock = [],{}
    for r in records:
        results.extend(evaluate(parent,r,dest,clock))
    if len(results)!=sum((r["status"]=="complete")+(r["admissible"]=="True") for r in records):
        raise ValueError("Missing trees")
    table(dest/"trees.tsv",results)
    write(dest/"verified.json",dict(dataset=f"p{index}",job=os.environ["SLURM_JOB_ID"],
        source=digest(__file__),parent=digest(parent/"verified.json"),processes=task_cpus(),
        tools={k:digest(shutil.which(k)) for k in ("mafft","FastTree")},
        clock=clock,files={"trees.tsv":digest(dest/"trees.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
