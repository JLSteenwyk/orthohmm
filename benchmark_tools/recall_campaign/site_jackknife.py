"""R248. Sensitivity of locally compatible explicit cross-source calls to deleting sites."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import gzip
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import time

import numpy as np

import flow_trees as driver
from flow_compatibility import compatible
from screen_combine import cache
from common import ARCHIVE,REC,PHY,write,read,digest,timed,task_cpus
from report import table

SEED = 73262025
N = 4


def samples(aligned):
    order = list(aligned)
    widths = {len(x) for x in aligned.values()}
    if len(widths)!=1 or 0 in widths:
        raise ValueError("Changed alignment width")
    length, = widths
    # Each site is omitted once and retained three times, in original order.
    ix = np.random.default_rng(SEED).permutation(length)%N
    data = np.frombuffer("".join(aligned.values()).encode("ascii"),np.uint8).reshape(len(order),length)
    for j in range(N):
        keep = ix!=j
        part = data[:,keep]
        if not (ix==j).any() or np.any((part==ord("-")).all(axis=1)):
            yield None
        else:
            yield b"".join(b">"+k.encode("ascii")+b"\n"+line.tobytes()+b"\n"
                           for k,line in zip(order,part))


def tree_call(executable,data):
    env = {**os.environ, "OMP_NUM_THREADS":"1", "OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"}
    p = subprocess.run([str(executable),"-lg"], input=data, capture_output=True, env=env)
    if p.returncode or not p.stdout.strip():
        raise ValueError(("FastTree failed",p.returncode,p.stderr[-500:]))
    return p.stdout.decode("ascii")


def families(d,source,block,records,active,max_trees):
    ix = np.flatnonzero(active)
    tags = block["family"][source[ix]//d.n]
    if (tags<0).any():
        raise ValueError("Missing context")
    numbers = np.unique(tags)
    sizes = np.array([len(records[i][0]) for i in numbers])
    order = numbers[np.argsort(-sizes,kind="stable")]
    if max_trees and max_trees<len(order):
        order = order[np.linspace(0,len(order)-1,num=max_trees,dtype=int)]
    return order.tolist()


def sample_trees(d,dest,records,items,baseline,threads,base,clock):
    p = driver.pipeline
    files = sorted(x.name for x in (d.root/"input").iterdir())
    seq,species = p._load_sequence_data(str(d.root/"input"),files)
    tree = p.parse_species_tree(d.out/PHY/"species_tree.rooted.nwk",files)
    tree_sha = digest(tree.path)
    binary = Path(shutil.which("FastTree"))
    famsa = ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa"
    prev = REC/f"results/R219-{d.name}/inputs.json"
    if digest(prev)!=read(base/"inputs.json")["reference"]:
        raise ValueError("Wrong toolchain receipt")
    orig = read(prev)
    if orig["builder"]!=digest(binary) or orig["tree"]!=tree_sha or orig["method"]!=digest(p.__file__):
        raise ValueError("Toolchain mismatch")
    config = p.PhylogenyConfig(mode="reconcile",species_tree=str(tree.path),aligner=str(famsa),
               tree_builder=str(binary),root_duplication_rule="species_overlap",
               pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
    raw_dir = dest/"trees"
    raw_dir.mkdir()
    write(dest/"plan.json",dict(items=items,seed=SEED,quarters=N,code=digest(__file__),
          toolchain=digest(prev),source=digest(base/"verified.json")))
    family_ids = baseline["family"][baseline["keys"]//d.n]
    order = np.argsort(family_ids,kind="stable")
    offsets = np.r_[0,np.cumsum(np.bincount(family_ids,minlength=len(records)))]

    def one(i):
        start = time.monotonic()
        genes,labels = records[i]
        if "H2" not in labels or not np.all(baseline["family"][genes]==i):
            raise ValueError("Context mismatch")
        name = f"Family{i:07d}"
        meta = read(base/"checkpoints"/(name+".json"))
        prior = base/"gene_trees"/(name+".raw.nwk")
        aln = base/"alignments"/(name+".faa")
        if meta["raw_tree_sha256"]!=digest(prior) or meta["species_tree_sha256"]!=tree_sha:
            raise ValueError("Changed original evidence")
        names = tuple(meta["genes"])
        if sorted(d.ids[g] for g in names)!=genes:
            raise ValueError("Mixed gene identifiers")
        mapping = {k:species[k] for k in names}
        aligned = p._read_fasta(aln)
        p._check_famsa_alignment(aligned,p._gene_tokens(names),seq)

        def infer(raw):
            text,out = p._choose_reconciliation(raw,name,names,tree.tree,mapping,config,False,False,())
            roots,encoded = driver.encode(d.ids,genes,d.sp,out)
            return roots,np.sort(encoded),sha256((text+"\n").encode()).hexdigest()

        old,calls,root_sha = infer(prior.read_text())
        k = order[offsets[i]:offsets[i+1]]
        match = 2*baseline["keys"][k]+baseline["high"][k]
        if (root_sha!=meta["rooted_tree_sha256"] or not np.array_equal(old,baseline["roots"][genes])
                or not np.array_equal(match,calls)):
            raise ValueError(("R223 control mismatch",name))
        issued = []
        report = dict(index=i,genes=len(genes),columns=len(next(iter(aligned.values()))),
                  prior_calls=len(match),aligned_sha256=digest(aln))
        for r,data in enumerate(samples(aligned)):
            if data is None:
                issued.append(None)
                report["raw_"+str(r)] = "NA"
                continue
            raw = tree_call(binary,data)
            path = raw_dir/f"{name}.{r}.nwk.gz"
            path.write_bytes(gzip.compress(raw.encode("ascii"),mtime=0))
            roots,calls,_ = infer(raw)
            issued.append((roots,calls//2))
            report["raw_"+str(r)] = digest(path)
        report.update(valid=sum(x is not None for x in issued),time_s=time.monotonic()-start)
        return i,report,issued

    rows = []
    out = [dict(family=np.full(d.n,-1,np.int32),roots=np.arange(d.n,dtype=np.int32),keys=[]) for _ in range(N)]
    with timed(clock,"delete_quarters"):
        with ThreadPoolExecutor(max_workers=threads) as pool:
            for j,future in enumerate(as_completed([pool.submit(one,i) for i in items])):
                i,report,result = future.result()
                genes = records[i][0]
                rows.append(report)
                for a,v in zip(out,result):
                    if v is not None:
                        roots,keys = v
                        a["family"][genes] = i
                        a["roots"][genes] = roots
                        a["keys"].append(keys)
                if (j+1)%100==0:
                    print("trees",j+1,len(items))
    table(dest/"families.tsv",sorted(rows,key=lambda r:r["index"]))
    for a in out:
        a["keys"] = np.sort(np.concatenate(a["keys"]+[np.empty(0,np.int64)]))
        if np.any(np.diff(a["keys"])<=0):
            raise ValueError("Repeated call")
    return out


def stability(keys,groups,prior,issued):
    modes = ("repeated","local","global_ok")
    counts = {key:np.zeros((len(keys),len(issued)),bool) for key in modes}
    for k,a in enumerate(issued):
        x,y = np.divmod(a["keys"],len(groups))
        if np.any(a["roots"][x]!=a["roots"][y]):
            raise ValueError("Inconsistent native predictions")
        local,global_ok,_ = compatible(groups,prior,a)
        for tag,mask in zip(modes,(slice(None),local,global_ok)):
            counts[tag][:,k] = np.isin(keys,a["keys"][mask],assume_unique=True)
    return dict(keys=keys,**counts)


def run(name,dest,max_trees):
    driver.validate()
    dest.mkdir()
    clock = {}
    threads = task_cpus()
    with timed(clock,"read"):
        d = driver.Input(name)
        base = REC/f"results/R223-{d.name}"
        if digest(base/"inputs.json")!=read(base/"verified.json")["files"]["inputs.json"]:
            raise ValueError("Altered input roster")
        records = read(base/"inputs.json")["records"]
        arm = cache(d,"R223","H2")
        z = cache(d,"R224","evidence")
        source = cache(d,"R135","phy")
        active = z["local"][:,1]&z["tree"][:,1]
        items = families(d,z["keys"],arm,records,active,max_trees)
        matched = np.isin(arm["family"][z["keys"]//d.n],items)
        original = z["keys"][active&matched]
        if not np.isin(original,arm["keys"],assume_unique=True).all():
            raise ValueError("Not in original H2")
        print("selected",len(items),"proposals",len(original))
    issued = sample_trees(d,dest,records,items,arm,threads,base,clock)
    with timed(clock,"assess"):
        result = stability(original,source["groups"],source["keys"],issued)
        np.savez_compressed(dest/"stability.npz",**result)
        counts = [dict(support=i,**{k:int((v.sum(axis=1)==i).sum())
                  for k,v in result.items() if k!="keys"}) for i in range(N+1)]
        table(dest/"counts.tsv",counts)
    driver.validate()
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=name,code=digest(__file__),
          threads=threads,pilot=max_trees,clock=clock,families=len(items),proposals=len(original),
          sources={k:digest(REC/f"results/{k}-{d.name}/verified.json") for k in ("R223","R224","R135")},
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("out")
    p.add_argument("--max-trees",type=int,default=0)
    args = p.parse_args()
    run(args.dataset,REC/"results"/args.out,args.max_trees)
