"""R277. Species connectivity with and without occupancy-prioritized marker budgets."""
import os
import sys
from statistics import median

import numpy as np

from partial_challenge import roster
from partial_markers import (REC,TAXA,SHARDS,WORKING,SequenceStore,labels,load_accuracy_checkpoint,
    digest,read_groups,verified,validate,write,timed,mincut,fingerprint)
from report import table


def connect(n,spans):
    labels = np.arange(n)
    for span in spans:
        owners = np.unique(labels[span])
        if len(owners)>1:
            labels[np.isin(labels,owners)] = owners[0]
    return int(len(np.unique(labels)))


def select(n,spans,limit=200,repeats=3):
    """Pool already sorted by occupancy/length. Keep tie-breaking independent of labels."""
    selected = []
    left = set(range(len(spans)))
    achieved = []
    for _ in range(repeats):
        group = list(range(n))
        part = []
        while len(set(group))>1 and left and len(selected)<limit:
            def components(i):
                return {group[t] for t in spans[i]}
            count,neg = max((len(components(i)),-i) for i in left)
            if count<2:
                break
            key = -neg
            links = components(key)
            root = min(links)
            group = [root if old in links else old for old in group]
            part.append(key)
            selected.append(key)
            left.remove(key)
        if len(set(group))>1:
            break
        if connect(n,[spans[i] for i in part])!=1:
            raise ValueError("Spanning forest is disconnected")
        achieved.append(tuple(part))
    selected.extend(sorted(left)[:limit-len(selected)])
    if len(set(selected))!=min(len(spans),limit):
        raise ValueError("Repeated selection")
    return sorted(selected),achieved


def stats(n,spans):
    columns = [int(t) for piece in spans for t in piece]
    counts = np.bincount(columns,minlength=n)
    k = connect(n,spans)
    return dict(markers=len(spans),components=k,uncovered=int((counts==0).sum()),
        least=int(counts.min()),links=len(columns),cut=mincut(n,spans) if k==1 else 0)


def investigate(root,ref):
    work = root/"out"/WORKING
    path = work/"phylogeny_candidate_superfamilies.txt"
    if (digest(path)!=ref["source"] or digest(root/"status.json")!=ref["status"]
            or fingerprint(root)!=ref["search"]):
        raise ValueError("Changed previous inputs")
    names,sp,x,y,_ = load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
    ids = {a:i for i,a in enumerate(names)}
    sp,x,y = map(np.asarray,(sp,x,y))
    clusters = list(read_groups(path,ids))
    labels(clusters,len(names))
    files = sorted(p.name for p in (root/"input").iterdir())
    store = SequenceStore.from_fasta_directory(root/"input",files)
    lengths = np.zeros(len(names),np.int32)
    for _,gene,l in store.get_gene_lengths():
        lengths[ids[gene]] = l
    if len(files)!=TAXA or np.any(lengths==0):
        raise ValueError("Invalid taxon count or length")
    a = [np.unique(sp[c]) for c in clusters if len(c)>1]
    codes = np.unique(sp[x].astype(np.int64)*TAXA+sp[y])
    links = [list(divmod(int(k),TAXA)) for k in codes]
    base = dict(case=root.name,search_components=connect(TAXA,links),
                family_components=connect(TAXA,a))
    results = []
    selection = []
    for old in ref["details"]:
        mask = old["policy"]=="mask"
        items = []
        for i,c in enumerate(clusters):
            species = sp[c]
            counts = np.bincount(species)
            genes = [int(j) for j in c if counts[sp[j]]==1]
            if len(genes)>=2 and (mask or len(genes)==len(c)):
                items.append((-len(genes),-median(lengths[genes]),i,genes))
        items.sort()
        spans = [sp[r[-1]].tolist() for r in items]
        if len(spans)!=old["eligible"]:
            raise ValueError("Pool changed")
        selected,rounds = select(TAXA,spans)
        for label,choices in (("rank",range(min(len(spans),200))),("all",range(len(spans))),("span",selected)):
            summary = stats(TAXA,[spans[i] for i in choices])
            if label=="rank" and (summary["cut"]!=old["minimum_cut"] or summary["markers"]!=old["markers"]):
                raise ValueError("Different baseline marker support")
            if label=="span" and summary["cut"]<len(rounds):
                raise ValueError("Impossible disjoint support")
            new = summary["cut"]>=3 and not old["admissible"]
            if mask and label=="span" and new:
                selection = [[names[g] for g in items[i][-1]] for i in choices]
            results.append(dict(**base,policy=old["policy"],method=label,**summary,
                      spanning=len(rounds) if label=="span" else None,new=new))
    return results,selection


def run(dest,sha):
    validate()
    data = verified(sha)
    dest.mkdir()
    clock = {}
    results = []
    for i in range(SHARDS):
        prior = roster(REC/f"results/R266-p{i}",i,sha)
        for r in data[i::SHARDS]:
            name = r["parent"]
            with timed(clock,name):
                detail,markers = investigate(REC/f"results/R253-p{i}"/name,prior.pop(name))
                results.extend(detail)
                if markers:
                    write(dest/(name+".json"),markers)
        if prior:
            raise ValueError("Unevaluated marker failure")
    table(dest/"bounds.tsv",results)
    write(dest/"verified.json",dict(dataset="assess",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),target=sha,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
