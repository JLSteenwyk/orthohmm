"""R259. Perturb complete species markers; never perturb the family evidence."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import time
import os
import shutil
import sys

import numpy as np

import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import phylogeny_pipeline as pp
from common import REC,PHY,digest,read,write,timed,task_cpus,frozen
from report import table
from stress_cli import validate

SEED = 61125
LABELS = ("control",)+tuple(f"d{x}" for x in range(8))


def choose(counts,omit):
    counts = np.asarray(counts)
    if counts.ndim!=2 or not np.all((counts>0).any(axis=0)):
        raise ValueError("Uncovered input")
    keep = np.ones(len(counts),bool)
    keep[np.array(omit,dtype=int)] = False
    missing = np.flatnonzero(~(counts[keep]>0).any(axis=0))
    occupancy = (counts>0).sum(axis=1)
    restore = sorted({max(np.flatnonzero(counts[:,i]>0),
                          key=lambda j:(occupancy[j],counts[j,i],-j)) for i in missing})
    keep[restore] = True
    if not np.all((counts[keep]>0).any(axis=0)):
        raise ValueError("Taxon dropped")
    return keep,restore,len(missing)


def schedule(n):
    if n<4:
        raise ValueError("Need four or more markers")
    rng = np.random.default_rng(SEED)
    return [sorted(x.tolist()) for _ in range(2) for x in np.array_split(rng.permutation(n),4)]


def inputs(root):
    src = root/"out"/PHY
    folder = src/"species_tree_inference"
    matrix = folder/"species_tree_alignment.faa"
    check = read(folder/"checkpoint.json")
    if (check["supermatrix_sha256"]!=digest(matrix)
            or check["species_tree_sha256"]!=digest(src/"species_tree.rooted.nwk")):
        raise ValueError("Altered tree input")
    taxa = sorted(pp.canonical_species_name(p.name) for p in (root/"input").iterdir())
    tokens = {f"s{i:08d}":name for i,name in enumerate(taxa)}
    combined = pp._read_fasta(matrix)
    if list(tokens)!=list(combined) or len(taxa)!=len(set(taxa)):
        raise ValueError("Nonmatching tokens")
    blocks,counts,sources = [],[],[]
    start = 0
    for marker in check["selected_family_ids"]:
        path = folder/"alignments"/(marker+".faa")
        aligned = list(pp._read_fasta(path).values())
        width, = set(map(len,aligned))
        part = [combined[t][start:start+width] for t in tokens]
        absent = ["-"*width]*(len(tokens)-len(aligned))
        if sorted(aligned+absent)!=sorted(part):
            raise ValueError("Unexpected marker span")
        blocks.append(part)
        counts.append([len(s.replace("-","")) for s in part])
        sources.append(dict(family=marker,offset=start,width=width,occupied=len(aligned),sha=digest(path)))
        start += width
    if any(len(s)!=start for s in combined.values()):
        raise ValueError("Unexplained columns")
    return tokens,blocks,np.array(counts),sources


def clades(tree):
    def taxa(node):
        return tuple(sorted(leaf.taxon.label for leaf in node.leaf_iter()))
    root = tuple(sorted(taxa(ch) for ch in tree.seed_node.child_node_iter()))
    internal = {taxa(node) for node in tree.internal_nodes() if node.parent_node is not None}
    return root,internal


def infer(dest,program,tokens,blocks,counts,task):
    label,omit = task
    keep,restore,missing = choose(counts,omit)
    matrix = dest/(label+".faa")
    raw = dest/(label+".raw.nwk")
    rooted = dest/(label+".nwk")
    with matrix.open("x") as f:
        for i,token in enumerate(tokens):
            seq = "".join(b[i] for b,use in zip(blocks,keep,strict=True) if use)
            print(">"+token,seq,sep="\n",file=f)
    start = time.monotonic()
    pp._run_to_file(pp._tree_command(program,matrix),raw,"marker jackknife")
    tree = pp._root_external_gene_tree(raw.read_text(),tokens,unrooted_rooting="min_variance")
    newick = tree.as_string(schema="newick",suppress_rooting=False,
            suppress_internal_node_labels=True,preserve_spaces=True).strip()
    with rooted.open("x") as f:
        print(newick,file=f)
    root,internal = clades(tree)
    if sorted(t for child in root for t in child)!=sorted(tokens.values()):
        raise ValueError("Invalid tree tips")
    line = dict(tree=label,columns=len(seq),markers=int(keep.sum()),uncovered=missing,
                restored=len(restore),initial_drop=",".join(map(str,omit)) or "none",
                put_back=",".join(map(str,restore)) or "none",wall_s=time.monotonic()-start,
                data=digest(matrix),raw=digest(raw),rooted=digest(rooted))
    print(label,line["markers"],line["wall_s"],flush=True)
    return line,root,internal


def run(dataset,dest):
    validate()
    root = frozen(dataset)
    tree = root/"out"/PHY
    folder = tree/"species_tree_inference"
    program = shutil.which("FastTree")
    if digest(program)!=read(REC/"results/R219-qfo/inputs.json")["builder"]:
        raise ValueError("Unverified FastTree")
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        tokens,blocks,counts,sources = inputs(root)
        table(dest/"markers.tsv",sources)
        tasks = list(zip(LABELS,[[]]+schedule(len(blocks)),strict=True))
    def compute(task):
        return infer(dest,program,tokens,blocks,counts,task)
    with timed(clock,"control"):
        control = compute(tasks[0])
        for key,path in (("data",folder/"species_tree_alignment.faa"),
                         ("raw",folder/"species_tree.raw.nwk"),("rooted",tree/"species_tree.rooted.nwk")):
            if control[0][key]!=digest(path):
                raise ValueError("Did not reproduce "+key)
    with timed(clock,"resample"):
        with ThreadPoolExecutor(max_workers=task_cpus()) as pool:
            outcomes = [control]+list(pool.map(compute,tasks[1:]))
    with timed(clock,"audit"):
        base,original = control[1:]
        records = []
        events = Counter()
        for line,root_node,internal in outcomes:
            records.append(dict(**line,original_root=root_node==base,internal=len(internal),
                        absent=len(original-internal),novel=len(internal-original)))
            if line["tree"]!="control":
                events.update(internal)
        support = [dict(tips=len(k),names="|".join(k),original=k in original,replicates=events[k])
                   for k in sorted(original|set(events))]
        table(dest/"clades.tsv",support)
        table(dest/"summary.tsv",records)
    validate()
    write(dest/"verified.json",dict(dataset=dataset,seed=SEED,code=digest(__file__),builder=digest(program),
          job=os.environ["SLURM_JOB_ID"],clock=clock,files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
