"""R896. Two label-order interventions inside the otherwise ordinary installed CLI."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from threading import Lock
from unittest.mock import patch

import numpy as np


def encoding(data):
    return sha256(json.dumps(data,sort_keys=True,separators=(",",":")).encode()).hexdigest()


def opposite(groups,sp,lengths,names,mapping,select):
    """Only replace vacated slots, never reorder retained representatives."""
    if (names!=sorted(names) or set(names)!=set(mapping) or len(names)!=len(groups)
            or len(set(mapping.values()))!=len(groups)):
        raise ValueError("Expected canonical IDs and a bijection")
    ids,masks = select(groups,sp,lengths)
    order = np.argsort([mapping[g] for g in names])
    other,check = select(groups[order],sp[order],lengths[order])
    swap = order[other]
    if not (np.array_equal(masks,check) and np.array_equal(groups[ids],groups[swap])):
        raise ValueError("Different taxon masks or group order")
    keep = set(ids)&set(swap)
    chosen = ids.copy()
    vacated = [i for i,g in enumerate(ids) if g not in keep]
    added = [g for g in swap if g not in keep]
    changed = []
    for i,g in zip(vacated,added,strict=True):
        x = ids[i]
        if groups[g]!=groups[x]:
            raise ValueError("Representative crossed a family")
        sizes = np.sort(lengths[groups==groups[x]])
        dist = np.abs(sizes-sizes[len(sizes)//2])
        limit = int(np.sort(dist)[2])
        if any(abs(int(lengths[k])-int(sizes[len(sizes)//2]))!=limit for k in (x,g)):
            raise ValueError("Not a cutoff tie")
        chosen[i] = g
        changed.append([names[x],names[g],limit])
    if set(chosen)!=set(swap):
        raise ValueError("Lost a representative")
    return ids,chosen,masks,changed


def split(tree):
    return sorted(sorted(leaf.taxon.label for leaf in node.leaf_iter())
                  for node in tree.seed_node.child_node_iter())


def alternate_root(root,tree,guide,owners,mapping,options):
    original = {leaf.taxon:leaf.taxon.label for leaf in tree.leaf_node_iter()}
    if len(original)!=len(owners) or set(original.values())!=set(owners):
        raise ValueError("Ambiguous leaves")
    other = {mapping[g]:v for g,v in owners.items()}
    if len(other)!=len(owners):
        raise ValueError("Changed tip count")
    try:
        for taxon,g in original.items():
            taxon.label = mapping[g]
        result = root(tree,guide,other,**options)
    finally:
        for taxon,g in original.items():
            taxon.label = g
    if result is not tree or {leaf.taxon.label for leaf in result.leaf_node_iter()}!=set(owners):
        raise ValueError("Lost gene in root comparison")
    return result


def run():
    from orthohmm import orthohmm as app, phylogeny_pipeline as pp, recovery_pipeline as rp
    if not Path(app.__file__).is_relative_to(sys.prefix):
        raise ValueError("Unpinned installation")
    plan = json.loads(Path("ties.json").read_text())
    if plan["worker"]!=sha256(Path(__file__).read_bytes()).hexdigest():
        raise ValueError("Changed tie observer")
    mapping = plan["rename"]
    if set(mapping)&set(mapping.values()) or len(mapping)!=len(set(mapping.values())):
        raise ValueError("Expected disjoint names")
    root,select = pp.root_gene_tree_min_duplication_loss,rp.representatives
    tested,records = [],[]
    lock = Lock()

    def names(groups,sp,lengths):
        path = Path("out/orthohmm_working_res/high_sensitivity_checkpoint/gene_names.txt")
        keys = path.read_text().splitlines()
        old,new,masks,replacements = opposite(groups,sp,lengths,keys,mapping,select)
        used = new if "R" in plan["switch"] else old
        tested.append(dict(requests=len(old),exchanged=replacements,
                           old=encoding(old.tolist()),new=encoding(new.tolist()),used=encoding(used.tolist())))
        return used,masks

    def conditional(tree,guide,owners,**kwargs):
        use = "T" in plan["switch"]
        if use:
            before = root(tree.clone(depth=2),guide,owners,**kwargs)
            actual = alternate_root(root,tree,guide,owners,mapping,kwargs)
        else:
            actual = before = root(tree,guide,owners,**kwargs)
        data = [encoding(sorted(owners)),encoding(split(before)),encoding(split(actual))]
        with lock:
            records.append(data)
        return actual

    with patch.object(rp,"representatives",names),patch.object(pp,"root_gene_tree_min_duplication_loss",conditional):
        try:
            app.main(sys.argv[1:])
        except SystemExit as ex:
            if ex.code not in (None,0):
                raise
    if len(tested)!=int(plan["arm"]=="recovery") or (plan["mode"]=="seq" and records):
        raise ValueError("Unexpected scope")
    with Path("contrast.json").open("x") as handle:
        json.dump(dict(roots=sorted(records),queries=tested,plan=encoding(plan)),handle,sort_keys=True)


if __name__=="__main__":
    run()
