"""R748. Check the four guide interventions and the six reported states without raw datasets."""
from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records


SITES = {"ob": ("OrthoBench",), "qfo": ("VGNC","SwissTrees","TreeFam-A"),
         "three": ("Three Kingdoms",), "ygob": ("YGOB",)}
M = ("precision","recall","f1")
A,B,C,D = CROSS = ("original_phy","original_expanded_guide","expanded_original_guide","expanded_phy")
SEQ, JOIN, RS, RP = "seq","expanded_closure","seq_recovery","phy_recovery"
CELLS = (SEQ,JOIN,A,D,RS,RP)
CONTRASTS = ((SEQ,JOIN),(SEQ,A),(JOIN,D),(A,D),(SEQ,RS),(D,RP),(RS,RP),(A,RP))
SWAPS = ((A,D),(A,B),(A,C),(B,D),(C,D))
MEASURES = M + ("tp","fp","fn","predicted_cross_species_pairs","groups","singletons")
STANDARD = {SEQ:("seq","control"),D:("phy","control"),RS:("seq","recovery"),RP:("phy","recovery")}


def item(ds, name, **keys):
    r, = records(name,dataset=ds,**keys)
    return r


def link(ds):
    source = item(ds,"R659_sources")
    original,expanded = [item(ds,t+"_trees") for t in ("R660","R661")]
    left,right = [item(ds,t+"_guides") for t in ("R663","R664")]
    receipts = {cell:item(ds,t+"_jobs")["sha256"]
                for cell,t in zip(CROSS,("R660","R663","R664","R661"),strict=True)}
    for branch,home,swap,inverse,start,stop,key in (
            ("original",original,left,right,A,D,"seed_sha"),
            ("expanded",expanded,right,left,D,A,"candidate_sha")):
        guide = "expanded" if branch=="original" else "original"
        if (home["branch"]!=branch or swap["branch"]!=branch or swap["guide_source"]!=guide
                or home["input_sha"]!=source[key] or home["candidate_families"]!=source[branch]
                or home["species_tree_families"]!=source[branch+"_markers"]
                or home["reconciled_families"]!=source[branch+"_trees"]
                or home["checkpoint_hits"]!=source[branch+"_reuse"]
                or int(home["aligned"])+int(home["checkpoint_hits"])!=int(home["reconciled_families"])
                or swap["home"]!=receipts[start] or swap["donor"]!=receipts[stop]):
            raise ValueError(("Unexpected source",ds,branch))
        if (swap["home_guide"]!=home["guide"] or swap["home_guide"]!=inverse["donor_guide"]
                or swap["source_raw"]!=home["raw_trees"]
                or swap["checkpoint_hits"]!=home["reconciled_families"]
                or swap["taxa"]!=inverse["taxa"]
                or any(swap["home_"+k]!=inverse["donor_"+k] for k in ("clades","nested"))
                or any(swap[k]!=inverse[k] for k in ("different_clades","shared_clades"))
                or any(swap[k]!=home[k] for k in ("candidate_families","reconciled_families","bypassed_families"))):
            raise ValueError(("Wrong guide or unequal family sets",ds,branch))
        if (int(swap["home_clades"])+int(swap["donor_clades"])-2*int(swap["shared_clades"])
                !=int(swap["different_clades"])):
            raise ValueError("Inconsistent clade counts")
    original_count = int(original["aligned"])
    control = item(ds,"R696_products",mode="phy",arm="control")
    if (original_count!=int(source["new_trees"]) or int(expanded["aligned"])!=0
            or any(expanded[k]!=control[n] for k,n in (("pairs","pairs"),("events","events"),("guide","tree")))):
        raise ValueError("Changed tree baseline")
    receipts[SEQ] = item(ds,"R696_products",mode="seq",arm="control")["membership"]
    receipts[JOIN] = source["candidate_sha"]
    for k in (RS,RP):
        receipts[k] = item(ds,"R222_ledger",mode=STANDARD[k][0])["execution"]
    summary = dict(dataset=ds,taxa=left["taxa"],proteins=source["n_genes"],multi_seed=source["multi_seed"],
                   new_alignments=original_count,**{k:source[k] for k in (
                       "original","expanded","original_markers","expanded_markers","original_trees","expanded_trees")},
                   **{k:left[k] for k in ("home_clades","donor_clades","shared_clades","different_clades")})
    return receipts,summary


def verify_stage(row, prior, ds, endpoint, label, n):
    if (label in CROSS or label==RP) and ds=="qfo":
        unit = "native"
    else:
        unit = "membership"
    if (row["unit"]!=unit or row["source_sha"]!=prior[label] or row["proteins"]!=n
            or not all(0<=float(row[k])<=1 for k in M)):
        raise ValueError(("Changed cell",ds,endpoint,label))
    if label in STANDARD:
        mode,arm = STANDARD[label]
        target = (item(ds,"R158_scores",mode=mode,arm=arm) if ds=="ygob" else
                  item(ds,"R492_audit",mode=mode,arm=arm,endpoint=endpoint))
        for k in M+("tp","fp","fn","groups","singletons"):
            check(row[k],target[k],k)


def delta(row, start, end, paired):
    for stat in ("tp","fp"):
        retained = int(row["retained_"+stat])
        lost = int(row["lost_tp" if stat=="tp" else "removed_fp"])
        added = int(row["added_"+stat])
        if (min(retained,added,lost)<0 or retained+lost!=float(start[stat])
                or retained+added!=float(end[stat])):
            raise ValueError("Wrong transition")
    if float(start["tp"])+float(start["fn"])!=float(end["tp"])+float(end["fn"]):
        raise ValueError("Changed reference")
    for k in M:
        check(row["delta_"+k],float(end[k])-float(start[k]),k)
        lo,hi = row[k+"_lo"],row[k+"_hi"]
        if paired:
            if not -1<=float(lo)<=float(hi)<=1:
                raise ValueError("Wrong paired interval")
        elif lo!="NA" or hi!="NA":
            raise ValueError("No family interval for pooled labels")


def split(row,a,b,c,d):
    f1,g1 = c-a,b-a
    f2,g2 = d-b,d-c
    for k,v in dict(change=d-a,family_first=f1,family_last=f2,guide_first=g1,guide_last=g2,
                    family=(f1+f2)/2,guide=(g1+g2)/2,interaction=g2-g1).items():
        check(row[k],v,k)
    check(float(row["family"])+float(row["guide"]),d-a,"net change")


def contrast(ds, endpoint, guide, cells, differences, effects):
    out = dict(dataset=ds,endpoint=endpoint,different_clades=guide["different_clades"])
    for k in MEASURES:
        value = effects[k,]
        if value["different_clades"]!=guide["different_clades"]:
            raise ValueError("Different guide")
        split(value,*(float(cells[tag,][k]) for tag in CROSS))
    for k in M:
        for tag in CELLS:
            out[tag+"_"+k] = cells[tag,][k]
        for part in ("family","guide","interaction"):
            out[part+"_"+k] = effects[k,][part]
    for title, transition in (("expansion",(A,D)),("recovery",(D,RP))):
        diff = differences[transition]
        for field in ("added_tp","lost_tp","added_fp","removed_fp","delta_f1","f1_lo","f1_hi"):
            out[title+"_"+field] = diff[field]
    return out


def study(ds):
    origins,guide = link(ds)
    out = []
    for ep in SITES[ds]:
        both = {}
        simple = {}
        for source,nodes,pairs in (("R662",CELLS,CONTRASTS),("R665",CROSS,SWAPS)):
            stage = keyed(records(source+"_cells",dataset=ds,endpoint=ep),"cell")
            diffs = keyed(records(source+"_differences",dataset=ds,endpoint=ep),"before","after")
            if sorted(k for k, in stage)!=sorted(nodes) or set(diffs)!=set(pairs):
                raise ValueError("Missing contrast")
            for (label,),r in stage.items():
                verify_stage(r,origins,ds,ep,label,guide["proteins"])
                if (label,) in both:
                    for k in MEASURES:
                        check(r[k],both[label,][k],k)
            for (a,b),r in diffs.items():
                delta(r,stage[a,],stage[b,],ep not in ("VGNC","TreeFam-A"))
            both.update(stage)
            if source=="R662":
                simple = diffs
            elif simple[A,D]!=diffs[A,D]:
                raise ValueError("Repeated contrast differs")
        if both[SEQ,]["groups"]!=guide["original"] or both[JOIN,]["groups"]!=guide["expanded"]:
            raise ValueError("Changed starting groups")
        effects = keyed(records("R665_effects",dataset=ds,endpoint=ep),"measure")
        if set(k for k, in effects)!=set(MEASURES):
            raise ValueError("Missing attribution")
        out.append(contrast(ds,ep,guide,both,simple,effects))
    return guide,out


def official():
    ref, = records("R747a_pairs")
    alt, = records("R747b_pairs")
    if (ref["assessment"]!="R155" or alt["assessment"]!="R666b" or
            any(ref[k]!=alt[k] for k in ("names","species"))):
        raise ValueError("Different QfO submissions")
    p = item("qfo","R222_ledger",mode="phy")
    if (ref["native"],ref["packed"],ref["count"])!=(p["pairs"],p["packed_pair_sha"],p["packed_pairs"]):
        raise ValueError("Wrong R155 link")
    if alt["native"]!=item("qfo","R660_trees")["pairs"]:
        raise ValueError("Wrong R660 link")
    for ep in SITES["qfo"]:
        v, = records("R747_native",endpoint=ep)
        check1 = item("qfo","R662_cells",cell=A,endpoint=ep)
        if (v["source"]!=check1["source_sha"] or v["pair_sha"]!=alt["packed"]
                or v["cells"]!=item("qfo","R662_jobs")["sha256"] or v["submitted"]!=alt["count"]
                or v["job"]!=item("qfo","R666b_jobs")["job"]
                or v["outside_roots"]!=check1["pairs_outside_final_groups"]
                or v["submitted"]!=v["retained"] or v["assessment"]!=item("qfo","R666b_jobs")["sha256"]):
            raise ValueError("Unmatched official assessment")
        for k in M:
            check(v[k],check1[k],k)


def run():
    official()
    stages,results = [],[]
    for ds in SITES:
        guide,contrasts = study(ds)
        stages.append(guide)
        results.extend(contrasts)
    table(HERE/"R748_guides.tsv",stages)
    table(HERE/"R748_breakdown.tsv",results)


if __name__=="__main__":
    run()
