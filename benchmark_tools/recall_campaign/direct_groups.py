"""Read original membership predictions without campaign score or reference loaders."""
from collections import Counter, defaultdict
import csv
import json
from math import comb
import re


def read_groups(path, parser):
    with path.open() as f:
        if parser=="iter_fastoma":
            reader = csv.reader(f,delimiter="\t")
            if next(reader)!=["Group","Protein"]:
                raise ValueError("Unexpected FastOMA columns")
            groups = defaultdict(list)
            for name,gene in reader:
                if not name.strip() or not gene.strip():
                    raise ValueError("Missing group or gene")
                groups[name.strip()].append(gene.strip())
            yield from groups.values()
            return
        for line in f:
            items = line.split()
            if not items:
                continue
            if parser in ("of_native","named"):
                if not items.pop(0).endswith(":"):
                    raise ValueError("Missing group label")
            elif parser=="iter_orthomcl":
                left,sep,part = line.partition(":")
                m = re.fullmatch(r"ORTHOMCL\d+\((\d+) genes?,\d+ taxa\)",left)
                data = [re.fullmatch(r"(.+)\([^()]+\)",token) for token in part.split()]
                if not sep or not m or len(data)!=int(m[1]) or not all(data):
                    raise ValueError("Unexpected OrthoMCL members")
                items = [m[1] for m in data]
            elif parser not in ("flat","read_clusters"):
                raise ValueError("Unexpected storage format")
            yield items


def raw_refs(label,folder,files):
    if label=="ob":
        blocked = folder/"low_certainty_assignments"
        for key in sorted(p for p in files if "/" not in p):
            mask = set((blocked/key).read_text().split()) if "low_certainty_assignments/"+key in files else set()
            genes = set((folder/key).read_text().split())
            yield genes-mask,mask
    elif label=="three":
        for line in (folder/"reference_orthogroups.txt").read_text().splitlines():
            names = line.split()
            if names:
                if len(names)!=len(set(names)):
                    raise ValueError("Duplicate BUSCO gene")
                yield set(names),set()
    elif label=="ygob":
        pillars = json.loads((folder/"reference_groups.json").read_text())
        for name,items in sorted(pillars.items()):
            if not name or not items or len(items)!=len(set(items)):
                raise ValueError("Malformed pillar")
            yield set(items),set()
    else:
        raise ValueError(label)


def group_inventory(partition,owners,*,complete=False):
    seen = Counter()
    n = 0
    for genes in partition:
        group = set(genes)
        if not group or len(group)!=len(genes) or any(k not in owners for k in group):
            raise ValueError("Empty, repeated or unknown gene")
        seen.update(group)
        n += 1
        yield group
    if not n:
        raise ValueError("Empty membership file")
    if complete and (len(seen)!=len(owners) or max(seen.values())!=1):
        raise ValueError("Not an exhaustive partition")


def memberships(data, owners, *, restore=False):
    if restore:
        # OrthoFinder's OrthoBench output sanitizes punctuation in accession tokens.
        lookup = {re.sub(r"[:,()]","_",k):k for k in owners}
        if len(lookup)!=len(owners):
            raise ValueError("Accession collision")
        return ([lookup[k] for k in g] for g in data)
    return data


def evaluate(study, refs, groups):
    # A group is not an equivalence class for methods with overlapping output.
    # Union the immediate neighbours of each labelled gene, not whole components.
    selected = set().union(*(g for g,mask in refs))
    if not selected or (study!="ob" and sum(len(g) for g,mask in refs)!=len(selected)):
        raise ValueError("Empty or overlapping reference")
    links = defaultdict(set)
    seen = Counter()
    n = 0
    for group in groups:
        n += 1
        seen.update(group)
        part = selected & group
        for g in part:
            links[g].update(group if study=="ob" else part)
    stats = dict(groups=n,assigned=len(seen),overlap=sum(v>1 for v in seen.values()))
    units = []
    for genes,mask in refs:
        if not genes or genes & mask or (study=="ob" and len(genes)<2):
            raise ValueError("Malformed family or uncertainty mask")
        hits = sum(len((links[g] & genes)-{g}) for g in genes)
        penalties = sum(len((links[g]-genes)-mask) for g in genes)
        if hits%2:
            raise ValueError("Nonreciprocal group links")
        # In OrthoBench each external protein penalizes the affected family.
        # BUSCO and YGOB instead allocate a between-family error half to each end.
        units.append((hits//2,penalties if study=="ob" else penalties/2,
                      comb(len(genes),2)-hits//2,1/(len(genes)-1) if study=="ob" else 1.))
    return units,stats


def score(study, folder, files, owners, path, parser, complete):
    refs = list(raw_refs(study,folder,files))
    if any(not genes<=owners.keys() for genes,_ in refs):
        raise ValueError("Reference gene not in input")
    items = memberships(read_groups(path,parser),owners,restore=study=="ob" and parser=="of_native")
    return evaluate(study,refs,group_inventory(items,owners,complete=complete))
