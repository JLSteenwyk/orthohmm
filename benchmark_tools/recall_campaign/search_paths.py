"""R904. Read the original two-arm graph experiment and trace exclusive predictions."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
import json
import os
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from benchmark_tools import score_search_sensitivity as search
from benchmark_tools.prepare_matched_graph_inputs import convert
from common import HERE, REC, digest, read, task_cpus, write
from endpoint_tables import keyed
from report import table

DATA = {
    "search_sensitivity_results_20260926":"d58b1603e563eda27d90cc113950fb28091c94d57233a60ec27b32e297ad729c",
    "matched_graph_readback_v2_20260926":"bbc9e6b40c75682e0336e3a466b8c2e740eed54f4b6a762203984bfa8c673a9f",
    "matched_graph_stage_trace_v2_20260926/results":"ccf85dff3c8e28d044e7d7a920a0006134066209419f9f009cd1431e8bb6c75c",
    "matched_graph_scores_20260926/results":"d31dbc0f4e3f02dfb534c8b59b559db00260227f23f2640b4fed13d5aee8ec89",
}
ARMS = ("hmm", "diamond")
CASES = ("baseline", "divergent", "divergent_turnover", "missing20",
         "taxon_count_control", "turnover", "uneven_taxa")
SEEDS = tuple(range(20261106,20261111))
PATHS = ("same_edges","shared_hits","arm_hits","other_edge","unconnected")
DIRECT = ("both","own_only","other_only","neither")


def require(ok,key):
    if not ok:
        raise ValueError(key)


def original():
    for name,checksum in DATA.items():
        path = HERE.parent/"results"/(name+".json")
        require(digest(path)==checksum, name)
        yield read(path)


def checked(items):
    for r in items:
        path = Path(r["path"])
        require(path.stat().st_size==r["bytes"] and digest(path)==r["sha256"], path)


def pair_digest(pairs):
    return sha256(json.dumps(sorted(pairs),separators=(",",":")).encode()).hexdigest()


def linked(pairs,n):
    i,j = zip(*pairs) if pairs else ([],[])
    graph = coo_matrix((np.ones(len(i),bool),(i,j)),shape=(n,n))
    return connected_components(graph,directed=False)[1]


def undirected(i,j,n):
    out = set()
    for a,b in zip(i,j,strict=True):
        require(0<=a<n and 0<=b<n,"foreign gene index")
        if a!=b:
            out.add((int(min(a,b)),int(max(a,b))))
    return out


def cross(edges,taxa):
    return {(i,j) for i,j in edges if taxa[i]!=taxa[j]}


def closure(labels,taxa):
    require(len(labels)==len(taxa),"label count")
    groups = defaultdict(list)
    for i,c in enumerate(labels):
        groups[c].append(i)
    return {(i,j) for group in groups.values() for i,j in combinations(group,2) if taxa[i]!=taxa[j]}


def membership(path,index,taxa):
    labels = [None]*len(index)
    for group,line in enumerate(path.read_text().splitlines()):
        require(line.strip(),"empty group")
        for gene in line.split():
            i=index[gene]
            require(labels[i] is None,("duplicate",gene))
            labels[i]=group
    require(None not in labels,"partial partition")
    return closure(labels,taxa)


def trace(own,other,truth,n):
    hits,edges,final = own
    rivals,alt,peer = other
    common = edges & hits & rivals
    tests = [linked(s,n) for s in (common & alt, common, edges & hits, edges)]
    opposite = linked(alt,n)
    strata = defaultdict(set)
    for a,b in final-peer:
        pair = a,b
        direct = DIRECT[2*(pair not in hits)+(pair not in rivals)]
        path = next((k for k,c in enumerate(tests) if c[a]==c[b]),4)
        strata[direct,PATHS[path],int(opposite[a]==opposite[b])].add(pair)
    for (direct,path,opposite_path),pairs in sorted(strata.items()):
        yield dict(direct=direct,path=path,other_path=opposite_path,
                   tp=len(pairs & truth),fp=len(pairs-truth),pairs_sha=pair_digest(pairs))


def check_stage(pairs,truth,prior):
    tp = len(pairs & truth)
    counts = dict(tp=tp,fp=len(pairs)-tp,fn=len(truth)-tp)
    rates = dict(precision=tp/len(pairs) if pairs else 0.,recall=tp/len(truth),
                 f1=2*tp/(len(truth)+len(pairs)))
    require(all(counts[k]==prior[k] for k in counts)
            and all(abs(rates[k]-prior[k])<=1e-14 for k in rates), "stage re-score")
    return {**counts,**rates}


def restore(row,receipt,grid,file):
    require((row["condition"], row["seed"], row["split"]) ==
            (receipt["condition"], receipt["seed"], receipt["split"]) ==
            (file["condition"],file["seed"],file["split"]), "search keys")
    genes,families,denoms = search.reference(row)
    paths = {name:[] for name in ARMS}
    raw = [r for r in receipt["outputs"] if r["path"].endswith(".tsv")]
    checked(raw)
    for item in raw:
        p = Path(item["path"])
        arm = p.parent.name
        paths[arm].append((p,p.stem+".fasta" if arm=="diamond" else None))
    require(len(paths["hmm"])==1 and len(paths["diamond"])==row["species"],"search count")
    summary = {k:row[k] for k in ("seed","condition","split")}
    for arm in ARMS:
        hits = [h for p,target in paths[arm] for h in search.read_hits(p,genes,arm,target)]
        values = [search.score(hits,genes,families,denoms,k)
                  for k in (grid if arm=="diamond" else [1.e-4])]
        summary[arm] = values if arm=="diamond" else values[0]
    require(summary==file,"search metrics")
    checked(raw)
    return genes,paths,summary


def observed(cell,prior,result,genes,paths,expected,truth):
    e = read(cell["execution"]["path"])
    native = read(cell["native_receipt"]["path"])
    artifacts = [cell[k] for k in ("execution","native_receipt","final_partition","truth")]
    artifacts += [*cell["inputs"],e["private_numeric"],*native["outputs"]]
    require(artifacts==prior["evidence"] and cell["truth"]==result["truth"]
            and result["prediction"]==cell["final_partition"], "receipt binding")
    checked(artifacts)
    check = read(e["private_numeric"]["path"])
    require(convert(paths,genes,cell["arm"])==check, "search to graph handoff")
    names = check["gene_names"]
    taxa = check["gene_to_species"]
    require((names,taxa)==expected, "gene order or species differ")
    index = {gene:i for i,gene in enumerate(names)}
    n = len(names)
    direct = undirected(check["hit_queries"],check["hit_targets"],n)
    stages = dict(direct_hits=cross(direct,taxa))
    folder = Path(cell["final_partition"]["path"]).parent
    for name in ("rbnh","multipass"):
        with np.load(folder/(name+"_edges.npz"),allow_pickle=False) as data:
            edges = undirected(data["sources"],data["targets"],n)
        stages[name+"_edges"] = cross(edges,taxa)
        stages[name+"_components"] = closure(linked(edges,n),taxa)
    for key in ("initial","multipass","final"):
        stages[key] = membership(folder/(key+".tsv"),index,taxa)
    require(set(stages)==set(prior["stages"]) and prior["stages"]["final"]==result["score"], "final")
    stages_read = [dict(stage=k,**check_stage(v,truth,prior["stages"][k]),pairs_sha=pair_digest(v))
                   for k,v in stages.items()]
    checked(artifacts)
    return (direct,edges,stages["final"]),stages_read


def analyze():
    scores,archive,prior,panel = original()
    checked([scores["plan"],*scores["receipts"]])
    design = read(scores["plan"]["path"])
    grid = design["evalue_grid"]
    require(len(grid)==15 and grid==scores["evalue_grid"] and scores["reporting_match_gate_passed"],"grid")
    cut = grid.index(1e-40)
    indices = [keyed(rows,"condition","seed","arm")
               for rows in (archive["cells"],prior["records"],panel["records"])]
    expected = set(product(CASES,SEEDS,ARMS))
    require(all(set(idx)==expected for idx in indices),"reporting cells")
    dates = set(product(CASES,range(20261101,20261111)))
    cases,stages,summary,exclusive = [],[],[],[]
    for row,item,file in zip(design["datasets"],scores["receipts"],scores["datasets"],strict=True):
        cond,seed = row["condition"],row["seed"]
        dates.remove((cond,seed))
        require(row["split"]==("reporting" if seed in SEEDS else "calibration"),"wrong fold")
        genes,paths,arr = restore(row,read(item["path"]),grid,file)
        cases.append(arr)
        if row["split"]=="calibration":
            continue
        print(cond,seed,flush=True)
        inputs = [row["truth"],*row["inputs"]]
        checked(inputs)
        ref = read(row["truth"]["path"])
        names = sorted(genes)
        codes = {s:i for i,s in enumerate(sorted({v[0] for v in genes.values()}))}
        taxa = [codes[genes[x][0]] for x in names]
        ids = {g:i for i,g in enumerate(names)}
        pairs = ref["ortholog_pairs"]
        truth = {tuple(sorted((ids[a],ids[b]))) for a,b in pairs}
        require(len(truth)==len(pairs)==ref["ortholog_pair_count"] and cross(truth,taxa)==truth, "truth")
        present = []
        key = dict(condition=cond,seed=seed)
        for arm in ARMS:
            tag = cond,seed,arm
            cell,earlier,reference = [idx[tag] for idx in indices]
            require(cell["inputs"]==row["inputs"] and cell["truth"]==row["truth"],"unmatched input")
            records,readback = observed(cell,earlier,reference,genes,paths[arm],(names,taxa),truth)
            stages.extend(dict(**key, arm=arm, **r) for r in readback)
            present.append(records)
        common = present[0][2] & present[1][2]
        for j,arm in enumerate(ARMS):
            final = present[j][2]
            hit = arr["hmm"] if j==0 else arr["diamond"][cut]
            summary.append(dict(**key,arm=arm,genes=len(names),homology_recall=hit["primary_recall"],
                                homolog_hits=hit["homolog_hits"],nonhomolog_hits=hit["nonhomolog_hits"],
                                positives=len(truth),tp=len(final & truth),fp=len(final-truth),
                                fn=len(truth-final),common_tp=len(common & truth),common_fp=len(common-truth),
                                shared_sha=pair_digest(common),truth_sha=row["truth"]["sha256"],
                                inference_sha=indices[0][cond,seed,arm]["execution"]["sha256"]))
            groups = list(trace(present[j],present[1-j],truth,len(names)))
            require(sum(r["tp"] for r in groups)==len((final-common)&truth) and
                    sum(r["fp"] for r in groups)==len(final-common-truth),"missing predictions")
            exclusive.extend(dict(**key,arm=arm,**r) for r in groups)
        checked(inputs)
    require(not dates and search.select_cutoff(cases,grid)==cut and scores["selected_cutoff"]==1e-40,
            "cutoff changed")
    calibration = [r for r in cases if r["split"]=="calibration"]
    reporting = [r for r in cases if r["split"]=="reporting"]
    trials = [search.aggregate(calibration,i) for i in range(len(grid))]
    final = search.aggregate(reporting,cut)
    require(trials==scores["calibration_grid"] and final==scores["reporting_overall"],"recall changed")
    grid_scores = [dict(split="calibration",cutoff=grid[i],chosen=int(i==cut),**r)
                   for i,r in enumerate(trials)]
    grid_scores.append(dict(split="reporting",cutoff=grid[cut],chosen=1,**final))
    checked([scores["plan"],*scores["receipts"]])
    return dict(paths=exclusive,stages=stages,counts=summary,grid=grid_scores)


def run(label):
    require(task_cpus()==1 and label.endswith("-history"), "allocation")
    dest = REC/"results"/label
    dest.mkdir()
    results = analyze()
    files = {}
    for k,rows in results.items():
        path=dest/(k+".tsv")
        table(path,rows)
        files[path.name]=digest(path)
    write(dest/"verified.json",dict(dataset="history",job=os.environ["SLURM_JOB_ID"],files=files,
        script=digest(__file__),sources=DATA,protocol=digest(HERE/"SEARCH_PATHS.md"),
        reader=digest(search.__file__),converter=digest(HERE.parent/"prepare_matched_graph_inputs.py")))


if __name__=="__main__":
    run(sys.argv[1])
