"""J016. Artificial, observable histories with inherited indels and copy turnover."""
from itertools import product
from math import exp
import random

import numpy as np
import pyvolve

from burst_panel import Branch,independent,join,leaves,newick,tree
from common import digest,write


KINDS = ("marker",)*40+("single",)*24+("recent",)*26+("ancient",)*18+("mixed",)*24
KEYS = tuple(f"U{i}" for i in range(8))


def design(key):
    if key not in KEYS:
        raise ValueError("Not in the prospective stress panel")
    i = int(key[1:])
    return dict(key=key,seed=190128001+i,taxa=18 if i<4 else 27,
              model="vt" if i%4<2 else "pmb",rate=.55 if i%2==0 else .95,clustered=False)


def background(spec):
    rng = random.Random(spec["seed"])
    guide = tree(spec["taxa"],rng)
    taxa = sorted(leaves(guide))
    rng.shuffle(taxa)
    observation = {s:rng.uniform(.52,.76) if i<len(taxa)//4 else rng.uniform(.87,.997)
                   for i,s in enumerate(taxa)}
    tempo = {s:rng.lognormvariate(-.045,.3) for s in taxa}
    return guide,observation,tempo


def family(spec,index,kind,guide,observation,tempo):
    rng = random.Random(spec["seed"]*1000+index)
    high = kind in ("ancient","mixed")
    burst = kind in ("recent","mixed")
    count = rng.choice((2,2,2,3)) if high else 1
    tips = {}
    totals = dict(duplications=0,losses=0,unobserved=0)

    def evolve(node,founder,path,rate,depth=0):
        terminal = not node.children
        scale = tempo[node.label] if terminal else 1.
        length = max(.0001,path*rate*scale*rng.lognormvariate(-.02,.2))
        if node is not guide and kind!="marker":
            loss = .23 if high else .12
            if rng.random()<1.-exp(-loss*path):
                totals["losses"]+=1
                return None
            if burst and depth<2 and rng.random()<1.-exp(-.5*path):
                totals["duplications"]+=1
                fraction = rng.uniform(.18,.82)
                children = [evolve(node,founder,path*(1-fraction),
                              min(2.4,max(.55,rate*rng.lognormvariate(0.,.36))),depth+1)
                            for _ in range(2)]
                return join("D",length*fraction,children)
        if terminal:
            if rng.random()>=observation[node.label]:
                totals["unobserved"]+=1
                return None
            gene = f"u{rng.getrandbits(80):020x}"
            if gene in tips:
                raise ValueError("Gene collision")
            tips[gene] = (node.label,founder)
            return Branch(gene,length)
        kids = [evolve(c,founder,c.length,rate,depth) for c in node.children]
        return join("S",length,kids)

    roots = [evolve(guide,k,rng.uniform(.08,1.1) if high else 0.,1.) for k in range(count)]
    root = None
    for node in roots:
        root = join("D",0.,[root,node])
    if root is None:
        return None,dict(index=index,tips={},kind=kind,**totals)
    speed = rng.uniform(.32,.59) if kind=="marker" else rng.uniform(.62,1.55)
    length = rng.randint(140,360)
    return root,dict(index=index,tips=tips,kind=kind,length=length,speed=speed,
               tree=newick(root,annotated=True),founders=count,**totals)


def speciation_pairs(root,owners):
    """Independent construction on the generator before serializing its tree."""
    def visit(node):
        if not node.children:
            return [node.label],set()
        (first,a),(second,b) = (visit(c) for c in node.children)
        pairs = a|b
        if node.label=="S":
            for x,y in product(first,second):
                if owners[x][0]==owners[y][0] or owners[x][1]!=owners[y][1]:
                    raise ValueError("Inconsistent speciation")
                pairs.add(tuple(sorted((x,y))))
        return first+second,pairs
    labels,pairs = visit(root)
    if len(set(labels))!=len(labels) or set(labels)!=set(owners):
        raise ValueError("Bad lineage identity")
    return pairs


def indels(root,length,seed):
    """Draw inherited base deletions and independent clade-specific insertions."""
    rng = np.random.default_rng(seed)
    names = leaves(root)
    index = {g:i for i,g in enumerate(names)}
    mask = np.ones((len(names),length),bool)
    additions = []
    def visit(node):
        row = [index[g] for g in leaves(node)]
        if node is not root:
            for _ in range(rng.poisson(min(5.,3*node.length))):
                start = int(rng.integers(0,length-4))
                end = min(length,start+int(rng.integers(2,18)))
                mask[row,start:end] = False
            for _ in range(rng.poisson(min(3.,1.4*node.length))):
                position = int(rng.integers(0,length))
                additions.append((position,int(rng.integers(2,15)),row))
        if not node.children and rng.random()<.11:
            cut = int(length*rng.uniform(.1,.36))
            if rng.random()<.5:
                mask[row,:cut] = False
            else:
                mask[row,-cut:] = False
        for child in node.children:
            visit(child)
    visit(root)
    if np.min(mask.sum(axis=1))<20:
        # Keep a central stretch in exceptional heavily pruned tips.
        mask[mask.sum(axis=1)<20,length//2-12:length//2+12] = True
    visible = np.zeros((len(names),length+sum(k for _,k,_ in additions)),bool)
    base = pos = 0
    for split,k,rows in sorted(additions,key=lambda item:item[0]):
        run = split-base
        visible[:,pos:pos+run] = mask[:,base:split]
        pos+=run
        visible[rows,pos:pos+k] = True
        pos+=k
        base = split
    visible[:,pos:] = mask[:,base:]
    return dict(zip(names,visible))


def proteins(root,spec,meta):
    index = meta["index"]
    seed = 1000*spec["seed"]+index
    visible = indels(root,meta["length"],seed*2+1)
    n = len(next(iter(visible.values())))
    state = np.random.get_state()
    try:
        np.random.seed((seed*2+2)%(2**32))
        part = pyvolve.Partition(models=pyvolve.Model(spec["model"],alpha=.75,num_categories=4),size=n)
        guide = pyvolve.read_tree(tree=newick(root),scale_tree=spec["rate"]*meta["speed"])
        sim = pyvolve.Evolver(partitions=part,tree=guide)
        sim(seqfile=False,infofile=False,ratefile=False,seed=seed)
        seqs = sim.get_sequences()
    finally:
        np.random.set_state(state)
    if seqs.keys()!=visible.keys() or any(len(seq)!=n for seq in seqs.values()):
        raise ValueError("Missing evolved residue or gene")
    return {name:"".join(c for c,keep in zip(seq,visible[name]) if keep)
            for name,seq in seqs.items()}


def generate(folder,spec,kinds=KINDS):
    folder.mkdir()
    (folder/"input").mkdir()
    guide,p,tempo = background(spec)
    names = sorted(leaves(guide))
    loci,owners,seqs,pairs = [],{},{},set()
    for index,kind in enumerate(kinds):
        root,meta = family(spec,index,kind,guide,p,tempo)
        loci.append(meta)
        if root is None or not root.children:
            meta["excluded"] = "fewer_than_two_observed_copies"
            continue
        known = speciation_pairs(root,meta["tips"])
        if independent(meta["tree"])!=(set(meta["tips"]),known):
            raise ValueError("Inconsistent LCA truth")
        if set(owners)&set(meta["tips"]):
            raise ValueError("Non-unique tip")
        owners.update(meta["tips"])
        pairs.update(known)
        seqs.update(proteins(root,spec,meta))
    history = folder/"history.json"
    write(history,dict(spec=spec,species_tree=newick(guide),detection=p,tempo=tempo,loci=loci))
    order = sorted(owners)
    random.Random(spec["seed"]+300).shuffle(order)
    files = []
    for t in names:
        genes = [g for g in order if owners[g][0]==t]
        if not genes:
            raise ValueError("No observed proteins for a taxon")
        f = folder/"input"/f"{t}.fasta"
        with f.open("x") as h:
            for g in genes:
                h.write(f">{g}\n{seqs[g]}\n")
        files.append(dict(path=f"input/{f.name}",bytes=f.stat().st_size,sha256=digest(f)))
    truth = folder/"truth.json"
    write(truth,dict(history=digest(history),species=names,extant_genes=len(owners),
                     ortholog_pairs=sorted(pairs),ortholog_pair_count=len(pairs),prepared_inputs=files))
    return dict(condition="stress",seed=spec["seed"],genes=len(owners),pairs=len(pairs),
                truth=str(truth),truth_sha256=digest(truth),input=str(folder/"input"))
