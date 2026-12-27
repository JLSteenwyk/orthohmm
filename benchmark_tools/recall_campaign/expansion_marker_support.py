"""R761. Compare guide topologies with common marker coverage requirements."""
from itertools import combinations
from statistics import median

from common import HERE
from expansion_summary import SITES,item
from report import table
from validation_register import records


ARMS = ("original","expanded")


def family_key(members):
    return sum(1<<i for i in set(members))


def validate(taxa,clades):
    full = (1<<taxa)-1
    if taxa<4 or len(clades)!=taxa-2 or any(
            c<0 or c&~full or not 1<c.bit_count()<taxa for c in clades):
        raise ValueError("Non-binary or incomplete rooted tree")
    if any(x&y not in (0,x,y) for x,y in combinations(clades,2)):
        raise ValueError("Incompatible clades")
    return full


def induced(clades,keep):
    rooted = {c&keep for c in clades if 1<(c&keep).bit_count()<keep.bit_count()}
    splits = {min(c,keep^c) for c in rooted if (keep^c).bit_count()>=2}
    if len(rooted)!=keep.bit_count()-2 or len(splits)!=keep.bit_count()-3:
        raise ValueError("Wrong induced tree")
    return rooted,splits


def topology(n,x,y,a,b):
    if min(len(a),len(b))!=n or max(len(a),len(b))!=n or min(min(a),min(b))<1:
        raise ValueError("Missing marker data")
    validate(n,x)
    validate(n,y)
    for threshold in (1,2,4):
        keep = family_key(i for i in range(n) if a[i]>=threshold and b[i]>=threshold)
        if keep.bit_count()<4:
            raise ValueError("Too few taxa for a split comparison")
        for unit,first,last in zip(("clade","split"),induced(x,keep),induced(y,keep),strict=True):
            size = len(first)+len(last)
            yield dict(minimum=threshold,retained=keep.bit_count(),unit=unit,per_tree=len(first),
                       shared=len(first&last),symmetric_difference=len(first^last),
                       fraction_different=len(first^last)/size)


def coverage(markers,n,minimum):
    full = (1<<n)-1
    masks = [int(m["members"],16) for m in markers]
    if (not masks or len({m["gene_set"] for m in markers})!=len(markers) or
            minimum!=max(2,(n+1)//2)):
        raise ValueError("Changed marker panel")
    for mask,m in zip(masks,markers,strict=True):
        if (mask<1 or mask&~full or mask.bit_count()!=int(m["taxa"]) or mask.bit_count()<2 or
                (mask.bit_count()<minimum)!=bool(int(m["placement"])) or
                not 0<int(m["residues"])<=mask.bit_count()*int(m["columns"])):
            raise ValueError("Invalid marker")
    occupancy = [sum(bool(mask&(1<<i)) for mask in masks) for i in range(n)]
    if min(occupancy)<1:
        raise ValueError("Missing tip")
    pairs = [sum(mask&both==both for mask in masks)
             for both in (family_key(pair) for pair in combinations(range(n),2))]
    width = sum(int(m["columns"]) for m in markers)
    return occupancy,dict(markers=len(markers),placements=sum(int(m["placement"]) for m in markers),
                columns=width,genes=sum(occupancy),min_count=min(occupancy),median_count=median(occupancy),
                max_count=max(occupancy),only_one=occupancy.count(1),fewer_than_four=sum(t<4 for t in occupancy),
                unshared_taxon_pairs=pairs.count(0),total_taxon_pairs=len(pairs),median_shared_markers=median(pairs),
                residue_fraction=sum(int(m["residues"]) for m in markers)/(width*n))


def study(ds):
    pinned = item(ds,"R659_sources")
    sw = item(ds,"R663_guides")
    n = int(sw["taxa"])
    tips,clades,summaries,genes = [],[],[],[]
    for k,arm in enumerate(ARMS):
        source = item(ds,"R760_sources",arm=arm)
        observed = records("R760_markers",dataset=ds,arm=arm)
        marker_set = {r["gene_set"]:r["members"] for r in observed}
        rows = records("R760_topology",dataset=ds,arm=arm)
        topology_set = {int(r["members"],16) for r in rows}
        stage = item(ds,("R660","R661")[k]+"_trees")
        t,support = coverage(observed,n,int(source["core"]))
        if (len(topology_set)!=len(rows) or len(rows)!=int(sw["home_clades"]) or int(source["taxa"])!=n
                or int(pinned[arm+"_markers"])!=len(observed) or source["gene_sha"]!=pinned[arm+"_marker_genes"]
                or source["guide"]!=stage["guide"] or stage["species_tree_families"]!=source["markers"]
                or any(support[p]!=int(source[p]) for p in ("markers","columns","placements","genes"))):
            raise ValueError("Changed inputs")
        summaries.append(dict(dataset=ds,arm=arm,taxa=n,**support))
        tips.append(t)
        clades.append(topology_set)
        genes.append(marker_set)
    shared = set(genes[0])&set(genes[1])
    if any(genes[0][key]!=genes[1][key] for key in shared):
        raise ValueError("Changed taxa for common marker")
    for r in summaries:
        r["shared_exact_markers"] = len(shared)
    contrasts = [dict(dataset=ds,**r) for r in topology(n,*clades,*tips)]
    first = contrasts[0]
    if first["shared"]!=int(sw["shared_clades"]) or first["symmetric_difference"]!=int(sw["different_clades"]):
        raise ValueError("Full comparison differs")
    return summaries,contrasts


def run():
    support,splits = [],[]
    for ds in SITES:
        overview,topologies = study(ds)
        support.extend(overview)
        splits.extend(topologies)
    table(HERE/"R761_support.tsv",support)
    table(HERE/"R761_splits.tsv",splits)


if __name__=="__main__":
    run()
