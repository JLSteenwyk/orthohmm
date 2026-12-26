"""R370. Artificial protein families with known founder copies, clade expansions and loss."""
from dataclasses import dataclass,replace
from itertools import combinations,product
import io
import os
import random
import sys

import dendropy
from dendropy.model.birthdeath import uniform_pure_birth_tree
import numpy as np
import pyvolve
from Bio import Phylo
from common import HERE,REC,digest,timed,write
from report import table

ROOT = REC/"simulation/bursts"
SEEDS = {16:tuple(range(73263201,73263207)),56:tuple(range(73263301,73263307))}
RATES = {"moderate":.35,"accelerated":.85}
LOCI = ("single",)*24+("burst",)*36+("ancient",)*12


@dataclass(frozen=True)
class Branch:
    label: str
    length: float
    children: tuple = ()


def newick(node,annotated=False,root=True):
    tag = node.label
    if node.children:
        tag = "("+",".join(newick(k,annotated,False) for k in node.children)+")"
        if annotated:
            tag += node.label
    return tag+(";" if root else f":{max(node.length,1e-7):.12f}")


def tree(taxa,rng):
    names = [f"s{i:03d}" for i in range(taxa)]
    rng.shuffle(names)
    t = uniform_pure_birth_tree(dendropy.TaxonNamespace(names),rng=rng)
    t.seed_node.edge.length = 0.
    depth = max(leaf.distance_from_root() for leaf in t.leaf_node_iter())
    def visit(node):
        children = tuple(visit(c) for c in node.child_node_iter())
        return Branch("S" if children else node.taxon.label,node.edge.length/depth,children)
    return visit(t.seed_node)


def leaves(node):
    if not node.children:
        return [node.label]
    return [x for b in node.children for x in leaves(b)]


def options(node):
    if 2<=len(leaves(node))<=6:
        yield node
    for child in node.children:
        yield from options(child)


def join(event,length,branches):
    kept = tuple(b for b in branches if b is not None)
    if len(kept)==1:
        return replace(kept[0],length=length+kept[0].length)
    return Branch(event,length,kept) if kept else None


def history(t,seed,idx,kind):
    rng = random.Random(1000*seed+idx)
    roster = sorted(leaves(t))
    target = None
    order = 0
    retained = [set(roster)]
    if kind=="burst":
        target = rng.choice(list(options(t)))
        order = 3+(idx%3)
    elif kind=="ancient":
        rng.shuffle(roster)
        half = len(roster)//2
        shared = len(roster)//5 if idx%2 else 0
        retained = [set(roster[:half+shared]),set(roster[half:])]
    elif kind!="single":
        raise ValueError("Unknown history")
    tips = {}
    def descend(node,origin,copy,rate):
        if node is target and copy is None:
            # Successive duplications within the same species branch; branch times add up.
            width = node.length/(order+1)
            def expand(k,track):
                if k==order:
                    tip_rate = rng.choice((.6,1.,1.5,2.))
                    return descend(replace(node,length=width),origin,track,tip_rate)
                return join("D",width,(expand(k+1,2*track),expand(k+1,2*track+1)))
            return expand(0,0)
        branch = node.length*rate
        if node.children:
            return join("S",branch,(descend(b,origin,copy,rate) for b in node.children))
        if node.label not in retained[origin] or (copy is not None and rng.random()<.10):
            return None
        gene = f"g{rng.getrandbits(64):016x}"
        if gene in tips:
            raise ValueError("Duplicate name")
        tips[gene] = (node.label,origin,copy)
        return Branch(gene,branch)
    if kind=="ancient":
        entry = replace(t,length=.3)
        root = join("D",0,(descend(entry,i,None,1.) for i in (0,1)))
    else:
        root = descend(t,0,None,1.)
    pairs = set()
    for a,b in combinations(sorted(tips),2):
        x,i,p = tips[a]
        y,j,q = tips[b]
        if x!=y and i==j and (p==q or p is None or q is None):
            pairs.add((a,b))
    return root,tips,pairs,dict(kind=kind,depth=order,descendants=sorted(leaves(target)) if target else [],
        sites=rng.randrange(150,451),rate=rng.uniform(.65,1.35) if kind!="single" else rng.uniform(.4,.7))


def independent(text):
    # Decode the serialized topology, inferring orthology only at speciation LCAs.
    t = Phylo.read(io.StringIO(text),"newick")
    pairs = set()
    def visit(node):
        if node.is_terminal():
            return [node.name]
        if len(node.clades)!=2 or node.name not in ("S","D"):
            raise ValueError("Ambiguous event")
        x,y = map(visit,node.clades)
        if node.name=="S":
            pairs.update(tuple(sorted(v)) for v in product(x,y))
        return x+y
    members = visit(t.root)
    if len(members)!=len(set(members)):
        raise ValueError("Duplicate label")
    return set(members),pairs


def simulate(root,sites,rate,seed):
    data = pyvolve.Partition(models=pyvolve.Model("wag"),size=sites)
    t = pyvolve.read_tree(tree=newick(root),scale_tree=rate)
    draw = pyvolve.Evolver(partitions=data,tree=t)
    draw(seqfile=False,infofile=False,ratefile=False,seed=seed)
    outputs = draw.get_sequences()
    if set(outputs)!=set(leaves(root)) or any(len(v)!=sites for v in outputs.values()):
        raise ValueError("Different sequences")
    return outputs


def materialize(folder,taxa,seed,clock):
    rng = random.Random(seed)
    t = tree(taxa,rng)
    names = sorted(leaves(t))
    folder.mkdir(parents=True)
    species_tree = folder/"species.nwk"
    species_tree.write_text(newick(t)+"\n")
    templates,owners,roots,history_rows,truth = [],{}, {},[],set()
    for i,kind in enumerate(LOCI):
        root,members,pairs,details = history(t,seed,i,kind)
        event_tree = newick(root,True)
        if (independent(event_tree)!=(set(members),pairs) or owners.keys()&members.keys()
            or not pairs or not members):
            raise ValueError("LCA truth mismatch")
        for gene,(sp,origin,copy) in members.items():
            owners[gene] = sp
            roots.setdefault(f"{i}.{origin}",[]).append(gene)
        truth.update(pairs)
        history_rows.append(dict(index=i,tree=event_tree,origins=members,**details))
        templates.append((root,details))
    record = folder/"histories.json"
    write(record,history_rows)
    order = {taxon:[] for taxon in names}
    for gene in sorted(owners):
        order[owners[gene]].append(gene)
    for genes in order.values():
        rng.shuffle(genes)
    results = []
    for condition,scale in RATES.items():
        label = f"{condition}_{seed}"
        work = folder/label
        (work/"input").mkdir(parents=True)
        with timed(clock,label):
            sequences = {}
            for i,(root,meta) in enumerate(templates):
                sequences.update(simulate(root,meta["sites"],meta["rate"]*scale,seed*100+i))
            files = []
            for taxon in names:
                f = work/"input"/(taxon+".fasta")
                f.write_text("".join(f">{x}\n{sequences[x]}\n" for x in order[taxon]))
                files.append(dict(path=str(f.relative_to(work)),bytes=f.stat().st_size,sha256=digest(f)))
            path = work/"truth.json"
            write(path,dict(scope="synthetic clade bursts and differential loss",species=names,
                  extant_genes=len(owners),families=roots,ortholog_pair_count=len(truth),
                  ortholog_pairs=sorted(truth),prepared_inputs=files,chronology=digest(record),
                  species_tree=digest(species_tree)))
            results.append(dict(condition=condition,seed=seed,taxa=taxa,parent=label,
                  input=str(work/"input"),truth=str(path),truth_sha256=digest(path),
                  tree=digest(species_tree),history=digest(record),genes=len(owners),
                  families=len(roots),pairs=len(truth),identical=len(sequences)-len(set(sequences.values()))))
    return results


def run(dest,taxa,index):
    seed = SEEDS[taxa][index]
    dest.mkdir()
    clock = {}
    files = materialize(ROOT/str(seed),taxa,seed,clock)
    table(dest/"studies.tsv",[{k:v for k,v in r.items() if k not in ("input","truth")} for r in files])
    write(dest/"verified.json",dict(dataset=f"x{taxa}p{index}",job=os.environ["SLURM_JOB_ID"],clock=clock,
          driver=digest(__file__),policy=digest(HERE/"R351_screen.tsv"),pyvolve=pyvolve.__version__,
          dendropy=dendropy.__version__,numpy=np.__version__,cases=files,
          files={"studies.tsv":digest(dest/"studies.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
