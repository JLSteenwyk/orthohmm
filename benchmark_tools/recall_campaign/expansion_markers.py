"""R760. Check marker selection and actual species-tree alignment blocks."""
import os
import sys

from common import PHY, REC, WORKING, digest, frozen, read, write
import expansion_guide as guides
import expansion_inputs as src
from expansion_phy import spec
from expansion_marker_support import ARMS, coverage, family_key, validate
from report import table


def study(pp,files,sequences,species,label,arm,pins):
    folder,driver = guides.data(label,arm)
    where = folder/"out"/PHY
    base = where/"species_tree_inference"
    record = read(where/"provenance_manifest.json")
    meta = record["species_tree_inference"]
    ck = read(base/"checkpoint.json")
    selected = meta["selected_family_ids"]
    partial = set(meta["placement_family_ids"])
    matrix = base/"species_tree_alignment.faa"
    guide = where/guides.GUIDE
    if record["results"]["species_tree_checkpoint_hit"]:
        raise ValueError("Expected a new guide")
    if (any(meta[k]!=ck[k] for k in ("minimum_core_taxa","selected_family_ids","placement_family_ids"))
            or len(selected)!=int(pins[arm+"_markers"]) or ck["status"]!="complete"
            or digest(guide)!=ck["species_tree_sha256"] or driver["guide"]!=ck["species_tree_sha256"]
            or digest(matrix)!=ck["supermatrix_sha256"] or not partial.issubset(selected)):
        raise ValueError("Checkpoint mismatch")
    if arm=="original":
        origin = frozen(label,"seq")/"out"/WORKING/src.CLUSTERS
        source = pins["seed_sha"]
    else:
        origin = frozen(label)/"out"/WORKING/src.CANDIDATES
        source = pins["candidate_sha"]
    if digest(origin)!=source or source!=record["input_cluster_sha256"]:
        raise ValueError("Changed families")
    inputs = [(f"Family{i:07d}",g) for i,g in enumerate(pp._read_clusters(origin))]
    tree = pp.parse_species_tree(guide,files).tree
    tips,subsets = guides.clades(tree)
    if set(tips)!=set(record["species_tree_taxa"]):
        raise ValueError("Changed taxa")
    data = pp.select_species_tree_families(inputs,species,sequences,tips)
    if [tag for tag,_ in data]!=selected:
        raise ValueError("Changed marker selection")
    names = src.compact(sorted(genes for _,genes in data))
    if names!=pins[arm+"_marker_genes"]:
        raise ValueError("Changed markers")
    index = {key:i for i,key in enumerate(tips)}
    def mask(members):
        return family_key(index[x] for x in members)
    splits = {mask(c) for c in subsets}
    validate(len(tips),splits)
    from_disk = pp._read_fasta(matrix)
    if set(from_disk)!={f"s{i:08d}" for i in range(len(tips))}:
        raise ValueError("Wrong tip keys")
    pos = 0
    markers = []
    for tag,genes in data:
        token = pp._gene_tokens(genes)
        source_fasta = pp._read_fasta(base/"candidate_fastas"/(tag+".faa"))
        if source_fasta!={x:sequences[g] for x,g in token.items()}:
            raise ValueError("Changed marker input")
        path = base/"alignments"/(tag+".faa")
        aligned = pp._read_fasta(path)
        if token.keys()!=aligned.keys():
            raise ValueError("Missing gene")
        blocks = {species[token[t]]:aligned[t] for t in token}
        width, = {len(v) for v in aligned.values()}
        if len(blocks)!=len(genes) or not width:
            raise ValueError("Not a single-copy alignment")
        for i,name in enumerate(tips):
            if blocks.get(name,"-"*width)!=from_disk[f"s{i:08d}"][pos:pos+width]:
                raise ValueError("Altered supermatrix")
        pos += width
        markers.append(dict(arm=arm,marker=tag,placement=int(tag in partial),taxa=len(blocks),
                members=hex(mask(blocks)),gene_set=src.compact(genes),columns=width,
                residues=sum(len(t.replace("-","")) for t in blocks.values()),alignment=digest(path)))
    if {len(v) for v in from_disk.values()}!={pos} or pos!=meta["supermatrix_columns"]:
        raise ValueError("Extra supermatrix columns")
    n = len(tips)
    coverage(markers,n,meta["minimum_core_taxa"])
    item = dict(arm=arm,taxa=n,core=meta["minimum_core_taxa"],markers=len(data),placements=len(partial),
        columns=pos,genes=sum(len(g) for _,g in data),gene_sha=names,guide=driver["guide"],
        supermatrix=digest(matrix),tip_order=src.compact(tips),checkpoint=digest(base/"checkpoint.json"),
        receipt=digest(folder/"verified.json"))
    return item,markers,[dict(arm=arm,members=hex(x)) for x in sorted(splits)]


def run(name):
    label = name.split("-")[1]
    dest = REC/"results"/name
    dest.mkdir()
    pp,files,_,_ = src.check_files(label)
    sequences,species = pp._load_sequence_data(str(frozen(label)/"input"),files)
    pins = spec(label)
    groups = dict(sources=[],markers=[],topology=[])
    for arm in ARMS:
        result,markers,clades = study(pp,files,sequences,species,label,arm,pins)
        groups["sources"].append(result)
        groups["markers"].extend(markers)
        groups["topology"].extend(clades)
    if len({r["tip_order"] for r in groups["sources"]})!=1:
        raise ValueError("Unmatched tip order")
    for stem,data in groups.items():
        table(dest/(stem+".tsv"),data)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=label,script=digest(__file__),
          files={(k+".tsv"):digest(dest/(k+".tsv")) for k in groups}))


if __name__=="__main__":
    run(sys.argv[1])
