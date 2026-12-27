"""R737. Conditional positive retention; descriptive, not a scoring change."""
import os
import re
import sys

from Bio import Phylo
import numpy as np

from orthohmm.phylogeny import canonical_species_name
import matched_calls as cli
from common import HERE, REC, PHY, digest, read, task_cpus, write
from recall_origins import checked
from report import table
from screen_combine import cache
import stages
import strata
from validation_register import records


ANNOTATIONS = {
    "swiss_domain_annotation_inventory_20260917.json":
        "d5e269158c2fb603acc0805a1c140a88758342d7b8e32b3094750ade22fbc06c",
    "swiss_duplication_features_v2_20260923.json":
        "97b0c4755d6a9df258d5c3f60fc0d5d25f1e5c09c42216c754a245a67d1942ec"}
FRAGMENT = re.compile(r"\(Fragments?\)", re.IGNORECASE)
FIELDS = ("control","recovery","peer","added","lost","oh_only","of_only")


def tip_features(tree, names, distances):
    """Compare a tip's terminal path with paths to sisters from the same parent."""
    tips = {a.name:a for a in tree.get_terminals()}
    if (len(tips)!=len(tree.get_terminals()) or len(names)!=len(tips) or set(names)!=set(tips)
            or any((a.branch_length or 0)<0 for a in tree.find_clades())
            or distances.shape!=(len(names),len(names)) or not np.isfinite(distances).all()
            or len(names)<2):
        raise ValueError("Invalid taxon lengths or labels")
    gap = distances.copy()
    np.fill_diagonal(gap,np.inf)
    relatives = []
    for name in names:
        tip = tips[name]
        lineage = tree.get_path(tip)  # excludes root
        node = lineage[-2] if len(lineage)>=2 else tree.root
        other = [node.distance(t) for t in node.get_terminals() if t!=tip]
        if not other or tip.branch_length is None:
            raise ValueError("Missing sister lineage or length")
        a,b = tip.branch_length,np.mean(other)
        relatives.append((a-b)/(a+b) if a+b else 0.)
    return gap.min(axis=1),np.asarray(relatives)


def annotation(d):
    tree = d.out/PHY/"species_tree.rooted.nwk"
    phy = records("R696_products",dataset=d.name,mode="phy")
    if len(phy)!=2 or {p["tree"] for p in phy}!={digest(tree)}:
        raise ValueError("Different R696 guide")
    flags = np.zeros(d.n,bool)
    files = {r["filename"]:r["sha256"] for r in records("R696_inputs",dataset=d.name)}
    size = len(files)
    species = {}
    seen = np.zeros(d.n,bool)
    for source in sorted((d.root/"input").iterdir()):
        if digest(source)!=files.pop(source.name):
            raise ValueError("Different protein input")
        taxon = None
        with source.open() as f:
            for line in f:
                if line.startswith(">"):
                    name, *text = line[1:].split(maxsplit=1)
                    i = d.ids[name]
                    if taxon is None:
                        taxon = int(d.sp[i])
                    if seen[i] or d.sp[i]!=taxon:
                        raise ValueError("Ambiguous protein or taxon")
                    seen[i] = True
                    flags[i] = bool(text and FRAGMENT.search(text[0].split(" OS=")[0]))
        species[taxon] = canonical_species_name(source.name)
    if files or not seen.all() or len(species)!=size:
        raise ValueError("Missing input or species")
    tree = Phylo.read(tree,"newick")
    distance = strata.distances(d)
    names = [species[i] for i in range(len(species))]
    gap,excess = tip_features(tree,names,distance)
    tips = [dict(taxon=i,proteome=k,nearest=gap[i],excess=excess[i],
                 flagged=np.count_nonzero(flags & (d.sp==i)) if d.name=="qfo" else None)
            for i,k in enumerate(names)]
    return flags,distance,gap,excess,tips


def covariates(d):
    proofs = {}
    for k in ("R001","R003","R005"):
        ticket, = records("TRACE_inventory",dataset=d.name,experiment=k)
        proof = REC/"results"/(k+"-"+d.name)/ticket["receipt"]
        if digest(proof)!=ticket["sha256"]:
            raise ValueError("Unverified trace")
        proofs[k] = ticket["sha256"]
    root = REC/"results"/("R001-"+d.name)
    baseline = read(root/"replay.json")
    for name in ("rbnh.npz","pre_refine.npy","seq.npy"):
        if digest(root/name)!=baseline["files"][name]:
            raise ValueError("Changed graph labels")
    with np.load(root/"rbnh.npz") as graph:
        degree = np.bincount(graph["x"],minlength=d.n)+np.bincount(graph["y"],minlength=d.n)
    trace = stages.checked(REC/"results"/("R003-"+d.name),"trace.npz","trace")
    pre,seq = [np.load(root/(k+".npy")) for k in ("pre_refine","seq")]
    size = np.bincount(pre)[pre]
    singleton = np.bincount(seq)[seq]==1
    return proofs,trace,size,degree,singleton


def thirds(value,eligible):
    lo,hi = np.quantile(value[eligible],[1/3,2/3])
    return value>=hi,value<lo,lo,hi


def axes(d,r,ev,trace,size,degree,singleton,flags,dist,gap,excess):
    x,y = r.x,r.y
    u,v = d.sp[x],d.sp[y]
    lx,ly = trace["lengths"][x],trace["lengths"][y]
    a,b = np.minimum(lx,ly),np.maximum(lx,ly)
    middle = (a>=150)&(b<1000)
    ratio = a/b
    entropy = np.minimum(trace["entropy"][x],trace["entropy"][y])
    unknown = trace["unknown"][x]+trace["unknown"][y]>0
    yield "short_min_lt150","both_150_999",a<150,middle,None,None
    yield "long_max_ge1000","both_150_999",b>=1000,middle,None,None
    yield "length_ratio_lt0.5","length_ratio_ge0.8",ratio<.5,ratio>=.8,None,None
    yield "entropy_min_lt3.5","entropy_min_ge3.5",entropy<3.5,entropy>=3.5,None,None
    yield "has_unknown","known",unknown,~unknown,None,None
    if d.name=="qfo":
        flag = flags[x]|flags[y]
        yield "fragment","unflagged",flag,~flag,None,None
    distance = dist[u,v]
    far,near,lo,hi = thirds(distance,r.positive & (distance>0))
    yield "far","near",far,near & (distance>0),lo,hi
    for label,z in (("isolation",gap),("excess",excess)):
        yield label+"_high",label+"_low",*thirds(np.maximum(z[u],z[v]),r.positive & (u!=v))
    if r.name=="SwissTrees":
        if any(digest(strata.RESULTS/k)!=sha for k,sha in ANNOTATIONS.items()):
            raise ValueError("Different annotations")
        masks = strata.swiss_masks(d,r)
        for k,l in (("Pfam_diff","Pfam_same"),("multiple_Pfam","at_most_one_Pfam"),
                    ("upper_dup","lower_dup")):
            yield k,l,masks[k],masks[l],None,None
    big = np.maximum(size[x],size[y])
    low = np.minimum(degree[x],degree[y])
    one = singleton[x]|singleton[y]
    yield "group_ge150","group_lt20",big>=150,big<20,None,None
    yield "isolate","degree_ge3",low==0,low>=3,None,None
    yield "seq_singleton","both_non_single",one,~one,None,None
    yield "indirect","has_hit",~ev["significant"],ev["significant"],None,None


def indicators(control,recovery,peer):
    return np.column_stack((control,recovery,peer,recovery & ~control,control & ~recovery,
                            recovery & ~peer,peer & ~recovery))


def counts(y):
    return dict(n=len(y),**dict(zip(FIELDS,y.sum(axis=0),strict=True)))


def compress(unit,y,left,right):
    """Equal-unit means only need counts by the two side denominators."""
    if (np.any(left & right) or min(unit)<0 or len(unit)!=len(y)
            or y.shape[1]!=len(FIELDS)):
        raise ValueError("Invalid unit or overlapping arms")
    def totals(mask):
        return np.stack([np.bincount(unit[z],minlength=n) for z in
                         [mask, *(mask & v for v in y.T)]],axis=1)
    n = int(max(unit))+1
    a,b = totals(left),totals(right)
    valid = (a[:,0]+b[:,0])>0
    key,inverse,nunits = np.unique(np.column_stack((a[valid,0],b[valid,0])),
                                   axis=0,return_inverse=True,return_counts=True)
    total = np.zeros((len(key),2*len(FIELDS)),np.int64)
    np.add.at(total,inverse.ravel(),np.column_stack((a[valid,1:],b[valid,1:])))
    fields = [k+"_"+name for k in ("a","b") for name in FIELDS]
    for (x,z),n,values in zip(key,nunits,total,strict=True):
        yield dict(a_n=x,b_n=z,units=n,**dict(zip(fields,values,strict=True)))


def panel(d,ref,ev,control,recovery,peer,covars,features):
    x,y = ref.x,ref.y
    positive = ref.positive
    if (not ref.present.all() or not np.array_equal(control.pred,ev["final"])
            or any(not np.array_equal(getattr(ref,k),ev[k]) for k in ("positive","x","y","fi"))):
        raise ValueError("Different label order or original predictions")
    hits = indicators(control.tp,recovery.tp,peer.tp)
    a,b = d.sp[x].astype(int),d.sp[y].astype(int)
    eligible = positive & (a!=b)
    pair = np.minimum(a,b)*len(features[-1])+np.maximum(a,b)
    strata_ = [("species",pair)]
    if ref.name!="TreeFam-A":
        strata_.append(("label",ref.fi))
    census = []
    matched = []
    def add(label,mask):
        for scope,area in (("all",positive),("cross",eligible)):
            census.append(dict(endpoint=ref.name,stratum=label,scope=scope,**counts(hits[mask & area])))
    add("all",positive)
    design = []
    done = set()
    for name,other,left,right,lo,hi in axes(d,ref,ev,*covars,*features[:-1]):
        desc = dict(endpoint=ref.name,stratum=name,reference=other)
        for label,mask in ((name,left),(other,right)):
            if label not in done:
                add(label,mask)
                done.add(label)
        design.append(dict(**desc,q33=lo,q67=hi))
        for kind,unit in strata_:
            # Include one-sided units, but not those with no rows on either side.
            rows = list(compress(unit,hits,eligible & left,eligible & right))
            matched.extend(dict(**desc,unit=kind,**z) for z in rows)
    return census,matched,design


def run(label):
    if task_cpus()!=1:
        raise ValueError("One reader only")
    _,ds = label.split("-")
    dest = REC/"results"/label
    dest.mkdir()
    d = cli.Dataset(ds)
    features = annotation(d)
    proofs,*covars = covariates(d)
    (item,path), = ((v,p) for v,p in cli.arms(ds) if v["configuration"]=="OrthoFinder-Phy")
    peer,_ = cli.predictions(d,item,path)
    ours = {(e,a):(v,h) for a,e,v,h in cli.ours(d,"OrthoHMM2-Phy")}
    output = dict(census=[],matched=[],design=[],tips=features[-1])
    for r in d.refs:
        for arm in ("control","recovery"):
            outcome,source = ours[r.name,arm]
            checked(r,"OrthoHMM2-Phy",arm,source,outcome)
        other = peer[r.name]
        checked(r,"OrthoFinder-Phy","external",item["sha256"],other)
        data = panel(d,r,cache(d,"R005",r.name),ours[r.name,"control"][0],
                     ours[r.name,"recovery"][0],other,covars,features)
        for k,values in zip(("census","matched","design"),data,strict=True):
            output[k].extend(values)
        print(r.name,len(data[0]),len(data[1]),flush=True)
    for k,rows in output.items():
        table(dest/(k+".tsv"),rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,
          driver=digest(__file__),peer=item["sha256"],proofs=proofs,reader=digest(cli.__file__),
          scoring=digest(HERE/"R668_scores.tsv"),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
