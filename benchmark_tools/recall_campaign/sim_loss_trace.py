"""R671. Trace true simulation relationships after selection and competitor scoring."""
import os
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import sim_compare_audit as confirm
from common import HERE, REC, WORKING, digest, labels, read, read_groups, verify, write
from panel import rows
from reference import contains, packed
from report import table
import search_trace as probe
from stages import direct_support
from timed_results import fingerprint


PINS = {
    "R653_scores.tsv": "4a425bae79b3294b1d97b8f98f90e9efa1f5365a26d7d2af3451371f63a58aae",
    "R653_overlap.tsv": "431f0448d5113799723395f7c83c75ad84698afacbb41aab2f16f9e2899c75f6",
    "search_trace.py": "50c2a37266aa1e19cbf4203e2f9d79f25dc0191ab40acd5d2d19a0ab187aac01",
    "sim_compare_audit.py": "f147d41c9391486def33cbbb60e9b48b82c4ea83931aef2163f16028325466a4",
    "R650_plan.tsv": "d81b19003347d1639f515d30632279421996453bb70fe2fbe738be7eea5fac88"
}
PLAN = confirm.plan
CATEGORIES = ("co_candidate","split_after_component","direct_hit_disconnected",
              "outside_filter_significant_if_scored","selected_not_significant","weak_and_filtered")


def checks():
    verify()
    if any(digest(HERE/f)!=v for f,v in PINS.items()):
        raise ValueError("Changed simulation inputs or scoring procedure")
    frames = []
    for file in ("R653_scores.tsv","R653_overlap.tsv"):
        frame = {(r["phase"],r["condition"],int(r["seed"]),r["mode"]):r for r in rows(HERE/file)}
        if len(frame)!=160:
            raise ValueError("Incomplete comparison")
        frames.append(frame)
    return frames


def patterns(old,new,other):
    return sum(mask*np.uint8(1<<i) for i,mask in enumerate((other,new,old)))


def account(info,mode,ev,bits,counts):
    # Classify the *latest* joint stage, also publishing overlapping marginals.
    opportunity = ev["expanded"] if mode=="phy" else ev["co_seed"]
    stage = np.select([opportunity,ev["connected"],ev["significant"],ev["would_pass"],ev["selected"]],
                      np.arange(5),default=5)
    if ((ev["significant"] & (~ev["would_pass"] | ~ev["selected"])).any() or
            (ev["co_seed"] & ~ev["expanded"]).any()):
        raise ValueError("Incompatible evidence stages")
    if len(bits)!=sum(int(counts[f"true_{i:03b}"]) for i in range(8)):
        raise ValueError("Missing positives")
    for i in range(8):
        mask = bits==i
        n = int(mask.sum())
        key = f"true_{i:03b}"
        if n!=int(counts[key]):
            raise ValueError("Wrong overlap coding")
        parts = np.bincount(stage[mask],minlength=len(CATEGORIES))
        if n and sum(parts)!=n:
            raise ValueError("Nonexhaustive diagnostic")
        yield dict(**info,mode=mode,state=key,count=n,**{k:int((flag & mask).sum()) for k,flag in ev.items()},
                   **{f"last_{k}":int(parts[j]) for j,k in enumerate(CATEGORIES)})


def edges(path,data,ref):
    x,y = [],[]
    with path.open() as f:
        for text in f:
            a,b,w = text.split()
            if not np.isfinite(float(w)):
                raise ValueError("Bad network edge")
            x.append(data.ids[a])
            y.append(data.ids[b])
    a,b = np.asarray(x,dtype=np.int64),np.asarray(y,dtype=np.int64)
    graph = coo_matrix((np.ones(len(a),np.uint8),(a,b)),shape=(data.n,data.n))
    _,component = connected_components(graph,directed=False)
    direct = contains(np.unique(packed(a,b,data.n)),ref.keys)
    return dict(saved_edge=direct,connected=component[ref.x]==component[ref.y])


def traced(base,case,truth,owners,dest):
    roots = [p/case/m for p in base for m in ("seq","phy")]
    root = roots[0]
    work = root/"out"/WORKING
    check = work/"high_sensitivity_checkpoint"
    h,edges_sha = fingerprint(root),digest(work/"orthohmm_edges.txt")
    if any(fingerprint(p)!=h or digest(p/"out"/WORKING/"orthohmm_edges.txt")!=edges_sha for p in roots[1:]):
        raise ValueError("Initial searches differ by method or setting")
    names = (check/"gene_names.txt").read_text().splitlines()
    ids = {g:i for i,g in enumerate(names)}
    if len(ids)!=len(names) or set(ids)!=set(owners):
        raise ValueError("Gene identifiers differ")
    sp = np.load(check/"gene_to_species.npy",allow_pickle=False)
    n = len(ids)
    pairlist = sorted(truth)
    a,b = np.array([(ids[x],ids[y]) for x,y in pairlist],np.int64).T
    if (sp[a]==sp[b]).any() or any(owners[x]==owners[y] for x,y in pairlist):
        raise ValueError("Within-species truth")
    ref = SimpleNamespace(n=n,x=a,y=b,keys=packed(a,b,n),present=np.ones(len(a),bool),eligible=sp[a]!=sp[b])
    data = SimpleNamespace(root=root,ids=ids,sp=sp,n=n,refs=[ref],checkpoint=check)
    # Same engine as R003 and same full target proteomes as the CLI; only
    # the diagnostic set of pairs to observe is supplied by this simulation.
    with patch.object(probe,"Dataset",lambda name:data):
        probe.trace(case,dest)
    log = read(dest/"verified.json")
    if log["directions"]!=2*len(a) or log["trace"]!=digest(dest/"trace.npz"):
        raise ValueError("Partial probes")
    with np.load(dest/"trace.npz",allow_pickle=False) as z:
        ev = direct_support(ref,dict(z))
    ev.update(edges(work/"orthohmm_edges.txt",data,ref))
    candidate = roots[1]/"out"/WORKING/"phylogeny_candidate_superfamilies.txt"
    if digest(candidate)!=digest(roots[3]/"out"/WORKING/candidate.name):
        raise ValueError("Changed pre-recovery families")
    for key,path in (("co_seed",work/"orthohmm_edges_clustered.txt"),("expanded",candidate)):
        group = labels(read_groups(path,ids),n)
        ev[key] = group[a]==group[b]
    return pairlist,ev,dict(hits=h,edges=edges_sha,receipt=digest(dest/"verified.json"))


def case(meta,doc,source,frames,folder):
    ready,_ = PLAN.materialize(meta,doc)
    name,truth,_,owners,species = ready
    phase,condition,seed = meta["phase"],meta["condition"],int(meta["seed"])
    base = [source[k,condition,seed]["base"] for k in confirm.OH[phase]]
    positive = confirm.native.pair_set(truth["ortholog_pairs"])
    pairs,ev,files = traced(base,name,positive,owners,folder/name)
    tag = dict(phase=phase,condition=condition,seed=seed)
    result = []
    for mode in ("seq","phy"):
        score,counts = (f[phase,condition,seed,mode] for f in frames)
        if any(r[k]!=meta[k] for r in (score,counts) for k in ("truth","input_digest")):
            raise ValueError("Different cohort")
        old,new = confirm.reference(source,ready,score)
        dest = PLAN.ROOT/score["batch"]/name
        predicted,_ = PLAN.sim.load_predictions(confirm.NAMES[True,mode],dest/"out",owners,species)
        other = confirm.native.pair_set(predicted)
        if PLAN.compact_hash(sorted(other))!=score["calls"]:
            raise ValueError("Changed competitor")
        for k,v in confirm.overlap(positive,old,new,other).items():
            if v!=int(counts[k]):
                raise ValueError("Changed observed sets")
        flags = [np.array([p in called for p in pairs]) for called in (old,new,other)]
        if (mode=="seq" and not np.array_equal(flags[0],ev["co_seed"])) or (
                mode=="phy" and (flags[0]&~ev["expanded"]).any()):
            raise ValueError("Inconsistent source products")
        result.extend(account(tag,mode,ev,patterns(*flags),counts))
    return result,dict(**tag,**files,positives=len(positive),truth=meta["truth"],inputs=meta["input_digest"])


def run(name):
    phase = name.split("-")[1]
    dest = REC/"results"/name
    dest.mkdir()
    frames = checks()
    source = confirm.stored()
    rows_all,files = [],[]
    for meta,doc in zip(*PLAN.inputs(),strict=True):
        if meta["phase"]!=phase:
            continue
        result,proof = case(meta,doc,source,frames,dest)
        rows_all.extend(result)
        files.append(proof)
    if len(files)!={"final":70,"additional_large":10}[phase]:
        raise ValueError("Incomplete history set")
    table(dest/"margins.tsv",rows_all)
    table(dest/"inputs.tsv",files)
    write(dest/"verified.json",dict(dataset=phase,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
        files={k:digest(dest/k) for k in ("margins.tsv","inputs.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
