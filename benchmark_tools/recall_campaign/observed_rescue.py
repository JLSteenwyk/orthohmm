"""R644: descriptive paired counts on existing predictions, never for training."""
import os
import sys
from types import SimpleNamespace

import numpy as np
from Bio import Phylo

import taxon_influence as ti
import strata
from common import HERE,PHY,REC,digest,read,timed,write
from panel import rows
from report import table
from stages import checked


def terminal(tree,names):
    """Rate proxy conditional on an inferred marker tree and its sampling."""
    terminals = {t.name:t for t in tree.get_terminals()}
    if set(terminals)!=set(names) or len(terminals)!=len(names):
        raise ValueError("Taxon labels do not match")
    ratios = []
    for gene in names:
        tip = terminals[gene]
        lineage = tree.get_path(tip)
        parent = lineage[-2] if len(lineage)>1 else tree.root
        other = [parent.distance(v) for v in parent.get_terminals() if v is not tip]
        if not other or min(other)<0 or tip.branch_length is None or tip.branch_length<0:
            raise ValueError("Invalid or unary node")
        den = np.median(other)
        ratios.append(tip.branch_length/den if den>0 else np.nan)
    return np.asarray(ratios)


def sampling(d):
    matrix = strata.distances(d)
    tree = Phylo.read(d.out/PHY/"species_tree.rooted.nwk","newick")
    roster = {}
    for file in (d.root/"input").iterdir():
        with file.open() as data:
            gene = next(line.split()[0][1:] for line in data if line.startswith(">"))
        roster[int(d.sp[d.ids[gene]])] = strata.canonical_species_name(file.name)
    if set(roster)!=set(range(len(matrix))):
        raise ValueError("Different sampling")
    speed = terminal(tree,[roster[k] for k in range(len(matrix))])
    q = matrix.copy()
    np.fill_diagonal(q,np.inf)
    nearest = q.min(axis=1)
    cut = np.quantile(nearest,2/3)
    return dict(dist=matrix,rate=speed,isolate=nearest>=cut,cut=float(cut))


def refinement(pre,seq,sp,x,y,qfo):
    # R005 groups count within-taxon pairs; QfO pair calls cannot.
    parent = pre[x]==pre[y]
    if qfo:
        parent &= sp[x]!=sp[y]
    same = seq[x]==seq[y]
    return parent&same,parent&~same


def features(z,r,x,y,fi):
    seq,pre,sp = z["seq"],z["pre"],r.sp
    trace = z["trace"]
    a,b = trace["lengths"][x],trace["lengths"][y]
    short,long = np.minimum(a,b),np.maximum(a,b)
    ratio = short/long
    ent = np.minimum(trace["entropy"][x],trace["entropy"][y])
    big = np.maximum(z["size"][pre[x]],z["size"][pre[y]])
    single = z["single"][x] | z["single"][y]
    low = np.minimum(z["degree"][x],z["degree"][y])
    u,v = sp[x],sp[y]
    proxy = z["sampling"]
    dist = proxy["dist"][u,v]
    near,far = z["cutoffs"]
    rate = np.maximum(proxy["rate"][u],proxy["rate"][v])
    isolated = proxy["isolate"][u]|proxy["isolate"][v]
    crossing = dist>0
    survive,split = refinement(pre,seq,sp,x,y,r.qfo)
    strata_ = dict(all=np.ones(len(x),bool),short_min_lt150=short<150,long_max_ge1000=long>=1000,
        both_150_999=(short>=150)&(long<1000),length_ratio_lt0_5=ratio<.5,
        length_ratio_ge0_8=ratio>=.8,entropy_min_lt3_5=ent<3.5,entropy_min_ge3_5=ent>=3.5,
        has_unknown=trace["unknown"][x]+trace["unknown"][y]>0,
        within_species=u==v,near=crossing&(dist<near),middle=(dist>=near)&(dist<far),
        far=dist>=far,group_lt20=big<20,group_20_149=(big>=20)&(big<150),group_ge150=big>=150,
        isolate=low==0,sparse_1_2=(low>0)&(low<3),degree_ge3=low>=3,
        seq_singleton=single,both_non_single=~single,
        both_survive_refinement=survive,refinement_loss=split,
        sparse_taxa=isolated&crossing,denser_taxa=~isolated&crossing,
        rate_contrast=(rate>=2)&crossing,rate_other=(rate<2)&crossing,
        rate_unavailable=~np.isfinite(rate)&crossing)
    if r.name=="SwissTrees":
        strata_.update(strata.swiss_masks(z["dataset"],SimpleNamespace(selected=r.selected,x=x,y=y,fi=fi,
                                                           families=r.families)))
    for token in ("length_ratio_lt0_5","length_ratio_ge0_8","entropy_min_lt3_5","entropy_min_ge3_5"):
        strata_[token[:-2]+"."+token[-1]] = strata_.pop(token)
    return strata_


def original(ev,r):
    remaining = r.positive&~ev["final"]
    parts = [("not_in_input",~r.present),("within_species",~r.eligible),("membership",ev["root"]),
             ("root_split",ev["events"]),("duplication",ev["candidate"]),
             ("copy_or_refinement",ev["pre_refine"]),
             ("transient_cluster",ev["initial"]|ev["multipass"]|ev["profile"]),
             ("different_leiden",ev["connected"]),("discarded_edge",ev["significant"]),
             ("missed_candidate_passes_hmm",ev["would_pass"]),("insufficient_direct_score",r.positive)]
    for k,take in parts:
        here = remaining&take
        yield k,here
        remaining = remaining & ~here
    if remaining.any():
        raise ValueError("Missing category")


def negatives(r,items):
    fields = 3 if r.name=="OrthoBench" else 2
    array = np.array(sorted(items),dtype=np.int64).reshape(-1,fields)
    return array[:,-2],array[:,-1],None


def subset(obs,items):
    # Tree benchmarks index a fixed universe including all measured FP.
    indices = np.array(sorted(items),dtype=np.int64)
    return {k:mask[indices] for k,mask in obs.items()}


def characterize(r,ev,z,mode,before,after,expected):
    obs = features(z,r,r.x,r.y,r.fi)
    def fp(items):
        return subset(obs,items) if r.macro else features(z,r,*negatives(r,items))
    retain = fp(before.fp&after.fp)
    fresh = fp(after.fp-before.fp)
    retired = fp(before.fp-after.fp)
    compare = z["trace_table"]
    extra = {"reciprocal":ev["reciprocal"],"indirect":~ev["significant"],
             "outside_component":~ev["connected"],"no_edge":~ev["edge"],
             "outside_candidate":~ev["candidate"]}
    if any(k not in obs and k not in extra for ep,k in compare if ep==r.name):
        raise ValueError("Missing original R006 stratum")
    strata_rows,lost = [],[]
    for tag,take in {**obs,**extra}.items():
        selected = r.positive&take
        n = int(selected.sum())
        ref = compare.get((r.name,tag))
        if ref and (int(ref["n"])!=n or int(ref["misses"])!=int((selected&~ev["final"]).sum())):
            raise ValueError(("Changed R006 stratum",tag))
        common = int((selected&before.tp&after.tp).sum())
        good = int((selected&~before.tp&after.tp).sum())
        bad = int((selected&before.tp&~after.tp).sum())
        row = dict(endpoint=r.name,mode=mode,stratum=tag,n=n,retained_tp=common,added_tp=good,
                lost_tp=bad,fn=n-common-good,retained_fp="NA",added_fp="NA",removed_fp="NA",
                raw_recall_before=(common+bad)/n if n else None,
                raw_recall_after=(common+good)/n if n else None,
                raw_delta=(good-bad)/n if n else None,
                fraction_of_misses_recovered=good/(n-common-bad) if n>common+bad else None)
        if tag in obs:
            row.update(retained_fp=int(retain[tag].sum()),added_fp=int(fresh[tag].sum()),
                       removed_fp=int(retired[tag].sum()))
        if tag=="all" and any(row[k]!=int(expected[k]) for k in
                ("retained_tp","added_tp","lost_tp","retained_fp","added_fp","removed_fp")):
            raise ValueError("Changed R493 contrast")
        strata_rows.append(row)
    if mode=="phy":
        for label,take in original(ev,r):
            if int(take.sum())!=int(z["lost_table"][r.name,label]["count"]):
                raise ValueError("Changed R005 event")
            recovered = take&after.tp
            lost.append(dict(endpoint=r.name,reason=label,misses=int(take.sum()),
                recovered=int(recovered.sum()),still_missing=int((take&~after.tp).sum()),
                direct=int((recovered&ev["significant"]).sum()),
                primary_edge=int((recovered&ev["edge"]).sum()),
                outside_component=int((recovered&~ev["connected"]).sum())))
        if sum(x["recovered"] for x in lost)!=int(expected["added_tp"]):
            raise ValueError("Not all gains accounted for")
    return strata_rows,lost


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock,stats,counts,inputs = {},[],[],{}
    with timed(clock,"sources"):
        d = ti.Dataset(ds)
        for run in ("R001","R003","R005","R006"):
            row, = [z for z in rows(HERE/"TRACE_inventory.tsv") if z["dataset"]==ds and z["experiment"]==run]
            inputs[run] = digest(REC/f"results/{run}-{ds}"/row["receipt"])
            if inputs[run]!=row["sha256"]:
                raise ValueError("Changed trace")
        pre,seq,_,_,current = ti.controls(d)
        folder = REC/f"results/R001-{ds}"
        if digest(folder/"rbnh.npz")!=read(folder/"replay.json")["files"]["rbnh.npz"]:
            raise ValueError("Changed degrees")
        with np.load(folder/"rbnh.npz") as z:
            degree = np.bincount(z["x"],minlength=d.n)+np.bincount(z["y"],minlength=d.n)
        trace = checked(REC/f"results/R003-{ds}","trace.npz","trace")
        paired = {(r["mode"],r["endpoint"]):r for r in rows(HERE/"R493_deltas.tsv")}
        table0 = {(r["endpoint"],r["stratum"]):r for r in rows(HERE/"TRACE_strata.tsv")}
        errors = {(r["endpoint"],r["reason"]):r for r in rows(HERE/"TRACE_lost.tsv")}
        z = dict(dataset=d,pre=pre,seq=seq,degree=degree,trace=trace,sampling=sampling(d),
                 size=np.bincount(pre),single=np.bincount(seq)[seq]==1,
                 trace_table=table0,lost_table=errors)
        for source in ("R493_deltas","TRACE_strata","TRACE_lost","TRACE_inventory"):
            inputs[source] = digest(HERE/f"{source}.tsv")
        inputs["tree"] = digest(d.out/PHY/"species_tree.rooted.nwk")
        inputs["R135"] = digest(REC/f"results/R135-{ds}/verified.json")
        if ds=="qfo":
            for data in ("swiss_domain_annotation_inventory_20260917","swiss_duplication_features_v2_20260923"):
                inputs[data] = digest(strata.RESULTS/(data+".json"))
    for mode in ("seq","phy"):
        with timed(clock,mode):
            old = ti.cache(d,"R135",mode)
            for r,before in zip(d.refs,current[mode],strict=True):
                ev = ti.cache(d,"R005",r.name)
                if (not r.present.all() or any(not np.array_equal(ev[k],getattr(r,k)) for k in
                        ("x","y","fi","positive")) or not np.array_equal(
                            before.pred,ev["final" if mode=="phy" else "seq"])):
                    raise ValueError("Incorrect pairing")
                info = table0[r.name,"all"]
                z["cutoffs"] = float(info["distance_q33"]),float(info["distance_q67"])
                after = (ti.Outcome(r,pairs=old["keys"]) if mode=="phy" and r.qfo
                         else ti.Outcome(r,groups=old["groups"]))
                delta,losses = characterize(r,ev,z,mode,before,after,paired[mode,r.name])
                stats.extend(delta)
                counts.extend(losses)
    table(dest/"traits.tsv",stats)
    table(dest/"origins.tsv",counts)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
       code=digest(__file__),cut=z["sampling"]["cut"],inputs=inputs,
       files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
