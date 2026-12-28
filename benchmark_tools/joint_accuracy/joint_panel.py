"""J001: two crossed masks on one observed sequence realization per history."""
from itertools import combinations
from pathlib import Path
import random

import pyvolve

from burst_panel import Branch, independent, join, leaves, newick, options, tree
from common import digest, write


PANELS = {"D": (2807001, 8, 16, 24, "wag"),
          "V": (2817001, 4, 20, 28, "lg"),
          "H": (2827001, 8, 18, 30, "jtt")}
DESIGN = ("marker",) * 40 + ("fast",) * 16 + ("recent",) * 12 + \
         ("ancient",) * 16 + ("mixed",) * 8
VIEWS = ("intact", "loss", "dropout", "both")


def design(key):
    base, n, small, large, model = PANELS[key[:1]]
    idx = int(key[1:])
    if not 0 <= idx < n or key != f"{key[0]}{idx}":
        raise ValueError("Unknown history")
    return dict(key=key, seed=base+idx, taxa=small if idx < n//2 else large,
                model=model, rate=0.45 if idx % 2 == 0 else 0.87,
                clustered=bool((idx % 4) >= 2))


def locus(species, seed, index, kind):
    """Copy identity sets the root partition. A local burst stays within its founder."""
    if kind not in DESIGN:
        raise ValueError("Unknown type of locus")
    rng = random.Random(seed*1000+index)
    ancient = kind in ("ancient", "mixed")
    copies = 2 if ancient else 1
    stem = rng.choice((.04, .12, .30, .65)) if ancient else 0.
    tips = {}

    def visit(node, branch, founder, target, track, scale):
        if node is target:
            depth = rng.choice((1, 2, 3))
            part = branch / (depth+1)

            def expand(level, number):
                if level == depth:
                    return visit(node, part, founder, None, number, rng.uniform(.7, 1.6))
                return join("D", part, (expand(level+1, 2*number),
                                        expand(level+1, 2*number+1)))
            return expand(0, 0)
        if node.children:
            return join("S", branch * scale, (
                visit(c, c.length, founder, target, track, scale) for c in node.children))
        gene = f"g{rng.getrandbits(80):020x}"
        if gene in tips:
            raise ValueError("Gene collision")
        tips[gene] = (node.label, founder, track)
        return Branch(gene, branch*scale)

    roots = []
    for j in range(copies):
        target = rng.choice(list(options(species))) if kind in ("recent", "mixed") else None
        roots.append(visit(species, stem, j, target, None, 1.))
    root = join("D", 0, roots)
    # Do not infer truth just from the same event-merging rule used for the tree.
    pairs = set()
    for a, b in combinations(sorted(tips), 2):
        x, i, p = tips[a]
        y, j, q = tips[b]
        if x != y and i == j and (p is None or q is None or p == q):
            pairs.add((a, b))
    labelled = newick(root, annotated=True)
    if independent(labelled) != (set(tips), pairs):
        raise ValueError("LCA truth disagrees with copy history")
    meta = dict(index=index, kind=kind, stem=stem, tree=labelled, tips=tips,
                length=rng.randint(130, 330),
                speed=rng.uniform(.35, .61) if kind=="marker" else rng.uniform(.75, 1.55))
    return root, pairs, meta


def detection(species, spec):
    rng = random.Random(1000*spec["seed"]+991)
    names = sorted(leaves(species))
    rng.shuffle(names)
    # A taxon's detection propensity affects every unrelated family.
    low = {"wag": .55, "lg": .48, "jtt": .38}[spec["model"]]
    return {t: (rng.uniform(low, low+.18) if i < len(names)//3 else rng.uniform(.93, .998))
            for i, t in enumerate(names)}


def masks(meta, species, spec, observed_rate):
    """Set causes independently; the joint sample retains neither kind of omission."""
    tips = meta["tips"]
    index = meta["index"]
    loss_rng = random.Random(2000*spec["seed"]+index)
    drop_rng = random.Random(3000*spec["seed"]+index)
    lost = set()
    if meta["kind"] in ("ancient", "mixed"):
        # Retain at least one founder per species before observation. The
        # clade-correlated arm creates patches of reciprocal retention.
        taxon_order = leaves(species)
        if not spec["clustered"]:
            loss_rng.shuffle(taxon_order)
        shared = loss_rng.choice((0, 0, 1, max(2, len(taxon_order)//4)))
        cut = loss_rng.randrange(len(taxon_order)//3, 2*len(taxon_order)//3+1)
        gone = [set(taxon_order[cut+shared:]), set(taxon_order[:cut])]
        if loss_rng.randrange(2):
            gone.reverse()
        lost.update(g for g,(sp,founder,_) in tips.items() if sp in gone[founder])
    else:
        rate = {"marker": .03, "fast": .16, "recent": .12}[meta["kind"]]
        lost.update(g for g in sorted(tips) if loss_rng.random() < rate)
    dropped = {g for g in sorted(tips) if drop_rng.random() < 1-observed_rate[tips[g][0]]}
    return lost, dropped


def evolve(node, spec, meta):
    model = spec["model"]
    opts = dict(alpha=.8, num_categories=4) if model == "jtt" else {}
    part = pyvolve.Partition(models=pyvolve.Model(model, **opts), size=meta["length"])
    t = pyvolve.read_tree(tree=newick(node), scale_tree=spec["rate"] * meta["speed"])
    evolver = pyvolve.Evolver(partitions=part, tree=t)
    evolver(seqfile=False, infofile=False, ratefile=False, seed=100*spec["seed"]+meta["index"])
    seqs = evolver.get_sequences()
    if seqs.keys() != meta["tips"].keys() or any(len(s) != meta["length"] for s in seqs.values()):
        raise ValueError("Simulation and lineage mismatch")
    return seqs


def generate(folder, spec, kinds=DESIGN):
    folder = Path(folder)
    folder.mkdir()
    rng = random.Random(spec["seed"])
    species = tree(spec["taxa"], rng)
    observed_rate = detection(species, spec)
    names = sorted(leaves(species))
    lost, dropped, pairs = set(), set(), set()
    tips, seqs, loci = {}, {}, []
    for idx, kind in enumerate(kinds):
        model, true, meta = locus(species, spec["seed"], idx, kind)
        if tips.keys() & meta["tips"].keys():
            raise ValueError("Non-unique identifier")
        seqs.update(evolve(model, spec, meta))
        l, d = masks(meta, species, spec, observed_rate)
        lost.update(l)
        dropped.update(d)
        tips.update(meta["tips"])
        pairs.update(true)
        loci.append(meta)
    history = folder / "history.json"
    write(history, dict(spec=spec, species_tree=newick(species), detection=observed_rate,
                        losses=sorted(lost), omissions=sorted(dropped), loci=loci))
    order = sorted(tips)
    rng.shuffle(order)
    result = []
    for view, excluded in zip(VIEWS, (set(), lost, dropped, lost | dropped), strict=True):
        dest = folder / view
        (dest/"input").mkdir(parents=True)
        files = []
        for sp in names:
            file = dest/"input"/f"{sp}.fasta"
            keep = [g for g in order if tips[g][0] == sp and g not in excluded]
            if not keep:
                raise ValueError("Complete species dropout")
            with file.open("x") as fp:
                for g in keep:
                    fp.write(f">{g}\n{seqs[g]}\n")
            files.append(dict(path=f"input/{file.name}", bytes=file.stat().st_size, sha256=digest(file)))
        genes = set(tips) - excluded
        truth = sorted((a,b) for a,b in pairs if a in genes and b in genes)
        path = dest/"truth.json"
        write(path, dict(species=names, extant_genes=len(genes), ortholog_pairs=truth,
                         ortholog_pair_count=len(truth), prepared_inputs=files, history=digest(history)))
        result.append(dict(condition=view, seed=spec["seed"], genes=len(genes), pairs=len(truth),
                      truth=str(path), truth_sha256=digest(path), input=str(dest/"input")))
    return result
