"""Label-blind calculation of R245p WP on independent proteomes."""
from pathlib import Path
from types import SimpleNamespace
import os
import shutil

import numpy as np
from numba import set_num_threads
from Bio import Phylo

import orthohmm.orthohmm as app
import leidenalg._c_leiden
from orthohmm.helpers import IndexedEdges
from orthohmm import phylogeny_pipeline as pipeline

import flow_parts as flow
import flow_shards as sharding
import flow_trees as driver
from copy_replay import direct_w, direct_profile, align
from simulate_consensus import profiles,data,nominate,trial
from fresh_verify import projected_groups
from common import ARCHIVE,REC,PHY,WORKING,digest,read,write,timed,task_cpus,labels,read_groups
from reference import contains,by_group
from joint_witness import reserve
from graft import ancestral_table

ORDER = ("W","P","WP")


def primary(root,names,sp,hits):
    original = root/"out"/WORKING/"orthohmm_edges.txt"
    ids = {x:i for i,x in enumerate(names)}
    x,y,w = [],[],[]
    with original.open() as f:
        for line in f:
            a,b,v = line.split()
            x.append(ids[a])
            y.append(ids[b])
            w.append(float(v))
    edges = IndexedEdges(names,np.array(x,np.int32),np.array(y,np.int32),np.array(w))
    if len(edges)!=read(root/"metrics.json")["counts"]["network_edges"]:
        raise ValueError("Incorrect graph")
    replay = root/"replay"
    (replay/WORKING).mkdir(parents=True)
    app.execute_leiden(.1,str(replay),edges=edges,include_isolates=True,seed=4)
    first = app.read_index_clusters(replay/WORKING/"orthohmm_edges_clustered.txt",names)
    use = ([],[],[]) if len(np.unique(sp))>=app.DEFAULT_COPY_SPLIT_MIN_DATASET_SPECIES else hits
    second = app.refine_cluster_indices(first,*use,edges.sources,edges.targets,sp,rbnh_scores=edges.weights)
    return labels(first,len(names)),labels(second,len(names))


def roster(g,active,part,sp):
    intact = flow.sources(g,active,part)["intact"]
    use,_ = flow.capped(part,intact,sp,300)
    if not np.array_equal(np.bincount(g[use])[g[use]],np.bincount(g)[g[use]]):
        raise ValueError("Partial source")
    assigned = np.bincount(g)[g]>1
    return sorted((tuple(sorted(item)),["H2"])
              for item in by_group(part,np.flatnonzero(use)).values()
              if assigned[item].any() and np.unique(g[item]).size>=2)


def context(d,g,can,seq,sp,hits,db,within,tree,species,pre,files):
    empty = np.empty(0,np.int64)
    active = (np.bincount(can)[can]==1)&(np.bincount(pre)[pre]>1)
    details = dict(shattered=int(active.sum()),graphs=0,blocks=0,tree_blocks=0)
    if not active.any():
        return empty,details
    binary = Path(os.environ["MCL_BIN"])
    if digest(binary)!=read(REC/"results/R218b-qfo/verified.json")["binary"]:
        raise ValueError("Incorrect MCL")
    store = trial.SequenceStore.from_fasta_directory(d.root/"input",files)
    genes,masks = trial.rec.representatives(seq,sp,db.lengths)
    extra,count = trial.mt.search(store,d.ids,sp,genes,masks,"BLOSUM62",1e-4,task_cpus())
    metrics = read(d.root/"metrics.json")["counts"]
    if metrics["recovery_candidates"]!=count or metrics["recovery_significant_hits"]!=len(extra[0]):
        raise ValueError("Not the R138 recovery data")
    h = trial.rec.evidence.leaders(sp,hits,extra)
    x = np.repeat(np.arange(d.n,dtype=np.int32),np.diff(h.offsets))
    y = h.target
    if not np.any(active[x]&active[y]&(pre[x]==pre[y])&(x!=y)):
        return empty,details
    prior = dict(offset=h.offsets,target=h.target,score=h.score,runner=h.runner_up)
    graph = flow.leaders(pre,active,prior)
    details["graphs"] = len(graph[0])
    folder = d.root/"copy_trees"
    folder.mkdir()
    part = sharding.partition(binary,graph,pre,active,folder/"components",task_cpus(),8,2.)
    plan = roster(g,active,part,sp)
    if not plan:
        return empty,details
    write(folder/"roster.json",plan)
    seqs,check = pipeline._load_sequence_data(str(d.root/"input"),files)
    if check!=species:
        raise ValueError("Taxon disagreement")
    famsa = ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa"
    builder = Path(shutil.which("FastTree"))
    previous = read(REC/"results/R219-qfo/inputs.json")
    if previous["aligner"]!=digest(famsa) or previous["builder"]!=digest(builder):
        raise ValueError("Different tree tools")
    config = pipeline.PhylogenyConfig(mode="reconcile",species_tree=str(tree.path),aligner=str(famsa),
                   tree_builder=str(builder),root_duplication_rule="species_overlap",
                   pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
    total,trees = driver.infer(d,plan,folder,config,tree,seqs,species,task_cpus(),("H2",))
    details.update(blocks=total,tree_blocks=trees)
    return direct_w(g,sp,within,h,dict(np.load(folder/"H2.npz"))),details


def blocked_roots(g,native):
    x,y = np.divmod(native,len(g))
    cross = g[x]!=g[y]
    protected = np.zeros(len(g),bool)
    protected[g[x[cross]]] = True
    protected[g[y[cross]]] = True
    return protected,native[~cross]


def protect(g,barrier,calls):
    if not len(calls) or not barrier.any():
        return calls
    new,extra,_,_ = reserve(g,[calls])
    blocked = np.zeros(len(g),bool)
    blocked[new[barrier[g]]] = True
    return extra[~blocked[new[extra//len(g)]]]


def predict(root,expected_taxa):
    driver.validate()
    set_num_threads(task_cpus())
    clock = {}
    with timed(clock,"prepare"):
        out = root/"out"
        names,sp,*hits = trial.load_accuracy_checkpoint(out/WORKING/"high_sensitivity_checkpoint")
        sp = np.asarray(sp,np.int32)
        ids = {k:i for i,k in enumerate(names)}
        n = len(ids)
        if n!=len(names) or len(np.unique(sp))!=expected_taxa:
            raise ValueError("Unexpected input")
        d = SimpleNamespace(ids=ids,n=n,sp=sp,root=root)
        can = labels(read_groups(out/WORKING/"phylogeny_candidate_superfamilies.txt",ids),n)
        g = projected_groups(root,ids)
        native = trial.native_pairs(out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
        blocked,within = blocked_roots(g,native)
        files = sorted(p.name for p in (root/"input").iterdir())
        tree = pipeline.parse_species_tree(out/PHY/"species_tree.rooted.nwk",files)
        _,species = pipeline._load_sequence_data(str(root/"input"),files)
        lca = ancestral_table(Phylo.read(tree.path,"newick"),{int(sp[i]):species[k] for k,i in ids.items()})
        db = data(names,root)
    with timed(clock,"prior"):
        pre,seq = primary(root,names,sp,hits)
    with timed(clock,"W"):
        w,details = context(d,g,can,seq,sp,hits,db,within,tree,species,pre,files)
        w = protect(g,blocked,w)
    with timed(clock,"P"):
        library,_ = profiles(g,sp,db)
        p = np.empty(0,np.int64)
        if library is not None:
            z,_ = nominate(library,clock)
            if len(z["a"]):
                result = align(library,z)
                p = protect(g,blocked,direct_profile(g,sp,lca,within,library,z,result))
    with timed(clock,"issue"):
        options = dict(W=w,P=p)
        results = {}
        for label in ORDER:
            new,extra,joins,conflict = reserve(g,[options[c] for c in label])
            a,b = np.divmod(extra,n)
            if (np.any(new[a]!=new[b]) or np.any(sp[a]==sp[b]) or contains(native,extra).any()
                    or np.any(blocked[g[a]]|blocked[g[b]]) or np.any(np.diff(extra)<=0)):
                raise ValueError("Invalid new pair")
            results[label] = (new,extra,dict(joins=joins,dropped=conflict,added=len(extra)))
        table = dict(names=np.array(names),previous=pre,sequence=seq,candidate=can,
                     original=g,native=native,**{k:r[0] for k,r in results.items()},
                     **{k+"_pairs":r[1] for k,r in results.items()})
        path = root/"copy_projection.npz"
        np.savez_compressed(path,**table)
        details.update(genes=n,protected=int(blocked.sum()),crossing=len(native)-len(within),projection=digest(path))
    write(root/"projection_cost.json",dict(code=digest(__file__),clock=clock,details=details,
          channels={k:r[2] for k,r in results.items()}))
    return names,ids,native,g,details,results
