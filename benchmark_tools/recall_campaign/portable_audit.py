"""Verify key reported results using only the research checkout and NumPy.

No scientific input files, installed OrthoHMM, network access, or writable
research folder are needed. This verifies compact evidence, not raw predictions.
"""
from math import isclose
from pathlib import Path
from statistics import median
from unittest.mock import patch

import numpy as np

import boundary_table
from common import HERE, read
import confirmation_summary
from endpoint_tables import keyed
import factorial_summary
import final_scores
import matched_frontiers
import tier_report
import stage_costs
import campaign_drift
import matched_overlap
from panel import rows
import aggregate_stability
import sim_compare_report
import sim_loss_report
import specimen_links
import stage_ledger
import wheel_check
import validation_register
import precision_balance
import functional_balance
import report_cards
import recall_points
import reference_influence
import function_summary
import risk_balance
import length_budget
import package_coverage
import expansion_summary
import functional_channels
import support_balance
import expansion_policy
import expansion_intervals
import expansion_marker_support
import guide_balance
import raw_compare
import second_balance
import second_limits
import direct_bound
import broad_report
import dense_inventory
import dense_errors
import broad_precision
import broad_contributions
import branch_summary
import copy_account
import copy_effects
import group_limits
import group_readback
import group_examples
import profile_scope
import group_interaction
import product_effects
import product_gaps
import root_effects
import representation_summary
import representation_audit
import stock_summary
import transfer_products
import price_check
import path_balance
import score_balance
import copy_factorial
import copy_guide_effects
import taxon_sensitivity
import bridge_panel
import bridge_check
import joint_omissions
import omission_check
import guide_summary
import path_effects
import tie_effects
import phase_effects
import recovery_margin
import margin_certificate
import donor_effects
import copy_joint
import split_limit
import split_certificate
import exchange_summary
import witness_effects
import component_limit
import component_effects
import median_effects
import tree_order_summary
import repeat_summary
import repeat_alternate_summary
import joint_targets
import joint_certificate
import order_summary
import repeat_final_summary
import partition_effects
import unavoidable_effects
import consequence_effects
import paired_requirements
import requirements_readback
import origin_summary
import input_summary
import yeast_summary
import yeast_composition
import release_products
import startup_cost
import overlap_units
import overlap_check
import guard_receipts
import anchor_changes
import anchor_intervals
import direct_contrasts


COSTS = ("wall_s","cpu_s","peak_anon_bytes","task_memory_peak_bytes","peak_rss_bytes")


def require(test,detail):
    if not test:
        raise ValueError(detail)


def same(a,b):
    if str(a)==str(b):
        return True
    if isinstance(b,(str,int,bool)):
        return False
    try:
        return isclose(float(a),float(b),rel_tol=1e-13,abs_tol=1e-13)
    except (TypeError,ValueError):
        return False


def match(path,computed):
    expected = list(rows(path))
    require(len(expected)==len(computed)>0,("Number of rows",path.name))
    for i,(r,c) in enumerate(zip(expected,computed,strict=True),2):
        require(set(c)<=set(r),("Extra columns",path.name,i))
        for key,val in r.items():
            value = "NA" if c.get(key) is None else c[key]
            require(same(val,value),(path.name,i,key,val,value))


def replay(module,targets):
    pending = {HERE/(r+".tsv") for r in targets}

    def compare(path,content):
        require(path in pending,("Unexpected report",path))
        pending.remove(path)
        match(path,list(content))

    # Only the final TSV writer is substituted. Use the same analysis,
    # compare each generated row to the checked-in file, write nothing.
    with patch.object(module,"table",compare):
        (module.main if module is confirmation_summary else module.run)()
    require(not pending,("Skipped reports",pending))


def rates(r):
    tp,fp,fn = [int(float(r[k])) for k in ("tp","fp","fn")]
    require(min(tp,fp,fn)>=0 and tp+fp and tp+fn,"Invalid counts")
    expected = dict(precision=tp/(tp+fp),recall=tp/(tp+fn),f1=2*tp/(2*tp+fp+fn),fnr=fn/(tp+fn))
    if "tn" in r:
        tn = int(r["tn"])
        require(tp+fp+tn+fn==int(r["n"]) and tn>=0,"Different synteny panel")
        expected["fpr"] = fp/(fp+tn)
    for k,v in expected.items():
        require(same(r[k],v),("Wrong rate",k,r[k],v))


def transfer():
    data = keyed(rows(HERE/"R158_scores.tsv"),"mode","arm")
    contrasts = keyed(rows(HERE/"R158_paired.tsv"),"mode")
    require(len(data)==4 and len(contrasts)==2,"Missing yeast scores")
    for mode in ("seq","phy"):
        base,new = (data[mode,k] for k in ("control","recovery"))
        rates(base)
        rates(new)
        pair = contrasts[mode,]
        for k in ("precision","recall","f1"):
            require(same(pair["d_"+k],float(new[k])-float(base[k])),("Wrong yeast delta",mode,k))
        for k,lost in (("tp","lost_tp"),("fp","removed_fp")):
            kept = int(pair["retained_"+k])
            require(kept+int(pair[lost])==float(base[k]) and kept+int(pair["added_"+k])==float(new[k]),
                    ("Wrong yeast overlap",mode,k))
    cols = ("dataset","mode","endpoint","subset")
    frames = keyed(rows(HERE/"R510_scores.tsv"),*cols,"arm","scope")
    tests = keyed(rows(HERE/"R511_intervals.tsv"),*cols,"against","metric")
    require(len(frames)==216 and len(tests)==180,"Incomplete external contrasts")
    for key,r in frames.items():
        if key[-1]=="pooled":
            rates(r)
    for key,r in tests.items():
        ref,metric = key[-2:]
        a,b = [float(frames[key[:-2]+(arm,"pooled")][metric]) for arm in (ref,"recovery")]
        for k,v in (("reference",a),("recovery",b),("delta",b-a)):
            require(same(r[k],v),("Different synteny contrast",key,k))


def timing_plan():
    records = list(rows(HERE/"R179_records.tsv"))
    prior = list(rows(HERE/"R178b_controls.tsv"))
    plan = list(rows(HERE/"R179_plan.tsv"))
    require(len(records)==len(prior)==len(plan)==36 and
            len({r["job"] for r in records+prior})==72,"Expected distinct 36 + 36 timings")
    for r,p in zip(records,plan,strict=True):
        require((p["cores"],p["memory_gib"])==("32","128")
                and all(r[k]==p[k] for k in ("run","block","position","size","mode","arm","freeze")),
                ("Unplanned timing",r["job"]))
    require(all(float(a["launch_time"])<float(b["launch_time"]) for a,b in zip(records,records[1:])),
            "Wrong launch order")
    links = keyed(rows(HERE/"R179_across_cpus.tsv"),"timing_job")
    require(len(links)==6,"Missing CPU check")
    for r in records:
        if r["size"]=="12" and r["arm"]=="candidate":
            check = links.pop((r["job"],))
            require(check["timing_receipt"]==r["receipt"] and check["matched"]=="True","Wrong CPU link")
    require(not links,"Surplus CPU checks")
    return records,prior


def variability(values,reported):
    require(len(values)==int(reported["n"])==3,"Not triplicate")
    m = median(values)
    for k,v in (("median",m),("minimum",min(values)),("maximum",max(values)),
                ("mad",median(abs(x-m) for x in values))):
        require(same(reported[k],v),("Bad timing statistic",k,reported[k],v))


def timings():
    records,prior = timing_plan()
    fresh = keyed(records,"block","size","mode","arm")
    old = keyed(prior,"block","size","method")
    detail = keyed(rows(HERE/"R179_paired.tsv"),"block","size","mode","metric")
    aggregate = keyed(rows(HERE/"R179_ratios.tsv"),"size","mode","metric")
    archived = keyed(rows(HERE/"R613_archived.tsv"),"block","size","mode","comparator_mode","metric")
    historical = keyed(rows(HERE/"R613_archive_summary.tsv"),"size","mode","comparator_mode","metric")
    for size in ("4","8","12"):
        for mode in ("seq","phy"):
            for k in COSTS:
                group = []
                for block in "ABC":
                    x,y = (fresh[block,size,mode,arm] for arm in ("control","candidate"))
                    row = detail.pop((block,size,mode,k))
                    ratio = float(y[k])/float(x[k])
                    require((x["job"],y["job"])==(row["control"],row["recovery"])
                        and abs(int(x["position"])-int(y["position"]))==1
                        and all(x[key]==y[key] for key in ("search_data","edges","genes","tree"))
                        and same(row["recovery_over_control"],ratio),("Wrong pair",block,size,mode,k))
                    group.append(ratio)
                summary = aggregate.pop((size,mode,k))
                variability(group,summary)
                require(int(summary["over_10pct"])==sum(x>1.10 for x in group)
                        and str(median(group)>1.10)==summary["median_over_10pct"],"Wrong overhead count")
                for method in ("seq","phy"):
                    ratios = []
                    for b in ("1","2","3"):
                        x,y = old[b,size,"new-"+mode],old[b,size,"of-"+method]
                        r = archived.pop((b,size,mode,method,k))
                        ratio = float(y[k])/float(x[k])
                        require((x["job"],y["job"])==(r["e5c_job"],r["of_job"])
                                and same(r["of_over_e5c"],ratio),"Bad historical contrast")
                        ratios.append(ratio)
                    variability(ratios,historical.pop((size,mode,method,k)))
    require(not (detail or aggregate or archived or historical),"Unexpected timings")


def installed_cases(regenerated, prior_calls, prior_scores):
    # Distinguish re-installing release01 with the distribution wheel
    # from reusing its research-only Leiden binary.
    pin = read(HERE/"R540_frozen.json")
    roster = {("73261201","divergent"), ("73261201","turnover"),
              ("73261301","turnover"), ("73261205","divergent_turnover")}
    require((HERE/"R725_cases.tsv").read_bytes()==(HERE/"R715_cases.tsv").read_bytes(),
            "Different clean simulation inventories")
    stock = keyed(rows(HERE/"R726_replay.tsv"), "case", "mode")
    require(set(stock)=={(c+"_"+s,m) for s,c in roster for m in ("seq","phy")},
            "Incomplete stock installation replay")
    require(len({r["stock"] for r in stock.values()})==1, "Mixed Leiden binaries")
    for (case,mode), row in stock.items():
        condition, seed = case.rsplit("_",1)
        k = (seed,condition,mode)
        inputs = regenerated[k[:2]]
        label = "R150" if inputs["phase"]=="final" else "R152"
        ref = prior_calls[k+("recovery",)]
        require(row["status"]=="exact" and row["reference"]==label and row["release"]==pin["app"]
                and row["stock"]!=pin["leiden"] and len(row["stock"])==64
                and row["inputs"]==inputs["input_digest"]
                and row["output"]==prior_scores[label][k]["output_sha256"]
                and row["expected_calls"]==ref["calls"]
                and all(row[key]==ref[key] for key in ref if key not in
                        ("dataset","phase","seed","condition","arm")), ("Stock replay mismatch", k))


def simulations():
    keys = ("seed", "condition")
    old = keyed(rows(HERE/"R714_cases.tsv"), *keys)
    new = keyed(rows(HERE/"R715_cases.tsv"), *keys)
    design = keyed(rows(HERE/"confirmation_design.tsv"), *keys)
    require(len(old)==80 and old.keys()==new.keys()==design.keys(), "Incomplete histories")
    for k, r in old.items():
        require(dict(r, dataset=r["phase"])==new[k], "Changed simulation")
        require(all(design[k][c]==r[c] for c in design[k] if c not in ("truth","run")),
                "Changed source inventory")
    runs = {label:keyed(rows(HERE/(label+"_scores.tsv")), *keys, "mode")
            for label in ("R149","R150","R151","R152","R653")}
    paired = keyed(rows(HERE/"R716b_counts.tsv"), *keys, "mode", "arm")
    require(len(paired)==480, "Missing readbacks")
    for (s,c,m,a), r in paired.items():
        ref = old[s,c]
        labels = ("R149","R150") if ref["phase"]=="final" else ("R151","R152")
        label = dict(original=labels[0],recovery=labels[1],orthofinder="R653")[a]
        prior = runs[label][s,c,m]
        require(r["phase"]==ref["phase"] and int(r["tp"])+int(r["fn"])==int(ref["positive_pairs"]),
                "Wrong simulation positives")
        for metric in ("tp","fp","fn","precision","recall","f1","groups","singletons","fragmented",
                       "merged","predicted_pairs","coverage"):
            require(same(r[metric],float(prior[metric])), ("Different simulation score", metric))
        if label=="R653":
            require(prior["calls"]==r["calls"],"Different comparator calls")
    installed_cases(new, paired, runs)
    replay = keyed(rows(HERE/"R717_replay.tsv"), "mode")
    require(set(replay)=={("seq",),("phy",)},"Missing installed arm")
    for (m,),r in replay.items():
        key = ("73261205","divergent_turnover")
        require(r["case"]=="divergent_turnover_73261205" and r["inputs"]==old[key]["input_digest"]
                and r["calls"]==paired[key+(m,"recovery")]["calls"]
                and r["output"]==runs["R150"][key+(m,)]["output_sha256"],"Different wheel run")


def examples():
    labels = keyed(rows(HERE/"R732_roster.tsv"),"label")
    data = keyed(rows(HERE/"R732_examples.tsv"),"label","arm")
    example = "RefOG049"
    require(len(data)==6,"Missing family examples")
    for label in ("RefOG025",example):
        info = labels[label,]
        n = int(info["n"])
        require(info["uncertain"]=="0","Uncertainty not handled in example")
        for arm in ("control","recovery","peer"):
            r = data[label,arm]
            method = "OrthoFinder-Phy" if arm=="peer" else "OrthoHMM2-Phy"
            source = "R694b_units" if arm=="control" else "R668_units"
            ref, = validation_register.records(source,index=info["index"],endpoint="OrthoBench",
                                               configuration=method)
            parts = list(map(int,r["parts"].split(",")))
            tp = sum(i*(i-1)//2 for i in parts)
            added = int(r["added_genes"])
            require(min(parts)>0 and n==sum(parts)==int(r["n"]) and added>=0
                    and (not added or len(parts)==1),"Count mismatch in family example")
            for field,v in dict(tp=tp,fp=n*added,fn=n*(n-1)//2-tp).items():
                require(int(r[field])==v==float(ref[field]),("Family discrepancy",label,arm,field))
    events = keyed(rows(HERE/"R732_events.tsv"),"label")
    join = events[example,]
    a,b = map(int,data[example,"control"]["parts"].split(","))
    require(join["evidence"]=="hmm_complement" and join["tree"]=="NA" and
            len(set(join["parts"].split(",")))==2 and a+b==int(join["n"])
            and int(join["between"])==a*b==int(data[example,"recovery"]["tp"])
            -int(data[example,"control"]["tp"]),"Not a whole-family recovery")
    tree = events["Family0022538",]
    require(tree["evidence"]=="two_speciations" and int(tree["sequence_cross"])==4
            and int(tree["between"])==2 and len(tree["tree"])==len(tree["alignment"])==64,
            "Unverified gene tree illustration")


def lengths():
    lookup = validation_register.records
    for ds in ("ob","three","qfo"):
        inputs = keyed(lookup("R696_inputs",dataset=ds),"filename")
        tips = keyed(lookup("R737_tips",dataset=ds),"proteome")
        files = keyed(lookup("R739_lengths",dataset=ds),"filename")
        require(inputs.keys()==files.keys() and {Path(k).stem for (k,) in files}=={k for k, in tips},
                "Different FASTA inventory")
        genes = sum(int(r["genes"]) for r in files.values())
        require({genes}=={int(r["genes"]) for r in lookup("R696_products",dataset=ds)},"Protein census")
        for (name,),row in files.items():
            require(int(row["residues"])>=int(row["genes"])>0 and
                    row["flagged"]==tips[Path(name).stem,]["flagged"],"Changed header counts")
    # R304 is an older development perturbation. Keep abstentions and
    # reproduce the paired resampling among completed seeds, not proteins.
    rng = np.random.default_rng(61125)
    draws = {n:rng.integers(n,size=(20000,n)) for n in range(2,11)}
    for mode in ("phy","seq"):
        cases = keyed(lookup("R304_scores",scope="affected",mode=mode,arm="recovery"),
                      "condition","seed","context")
        for condition in ("baseline","divergent"):
            values = []
            for seed in range(20261101,20261111):
                a,b = [cases[condition,str(seed),key] for key in ("clean","censored")]
                require(a["positives"]==b["positives"],"Censoring changed truth")
                for v in (a,b):
                    if v["status"]=="complete":
                        require(same(v["recall"],int(v["tp"])/int(v["positives"])),"Changed recall")
                    else:
                        require(v["status"]=="no_connected_markers" and v["recall"]=="NA",
                                "Changed abstention")
                if a["status"]==b["status"]=="complete":
                    values.append(float(b["recall"])-float(a["recall"]))
            ref, = lookup("R304_intervals",mode=mode,condition=condition,metric="recall",
                          scope="affected",contrast="recovery_penalty")
            d = np.asarray(values)
            low,high = np.quantile(d[draws[len(d)]].mean(axis=1),[.025,.975])
            for field,x in dict(attempted=10,complete=len(d),mean=d.mean(),lo=low,hi=high).items():
                validation_register.check(ref[field],x,field)
        for v in lookup("R310_space",mode=mode,policy="length_only"):
            ref, = lookup("R492_audit",mode=mode,arm="recovery",endpoint=v["endpoint"])
            # The raw FN includes within-species positives even when the
            # QfO submission cannot contain such pairs.
            require(int(ref["fn"])==int(v["available"])+int(v["unrecovered"])
                    and int(ref["eligible_positives"])-int(ref["tp"])==int(v["eligible"]),
                    "Length opportunities")
            validation_register.check(float(v["max_f1"])-float(ref["f1"]),v["max_gain"],"length gain")


def lookup_control():
    # Re-use the file checks, not the stock experiment designation.
    lookup = validation_register.records
    require(len(stock_summary.check("R892", ("qfo",))) == 2, "Both lookup arms")
    base, = lookup("R810_parity")
    accepted, = lookup("R837a_parity")
    margins = lookup("R838_margins")
    require(len(margins) == int(base["blocks"]), "Profile blocks")
    for mode in ("seq", "phy"):
        row, = lookup("R893_parity", mode=mode)
        detail = lookup("R893_blocks", mode=mode)
        profile = lookup("R893_stages", mode=mode)
        stock_summary.observer(row, detail, base)
        require(row["hits"] == accepted["hits"] and row["tested"] == row["matching"]
                and all(row[k] == "1" for k in ("scores_exact", "profiles_exact", "complete_pair"))
                and all(row[k] == "0" for k in ("choices", "score_differences", "evalue_differences",
                            "lost", "gained", "reordered_queries", "reordered_targets", "reordered_rows")),
                ("Altered lookup parity", mode))
        for a, b, h in zip(detail, profile, margins, strict=True):
            require(a["block"] == b["block"] == h["block"] and a["tested"] == h["tested"]
                    and a["passed"] == h["passed"] and b["profiles_differ"] == "0"
                    and b["calls"] == b["expected"] == "52" and b["state_equal"] == "1",
                    ("Per-pass evidence", mode, b["block"]))


def official_copy():
    get = validation_register.records
    submissions = keyed(get("R805_native"), "run", "endpoint")
    total = 0
    for policy, parent, run in (("no_medium","R797","R802"),("no_large","R798","R803"),
                                ("neither","R799","R804")):
        prediction, = get(parent+"_jobs",dataset="qfo")
        audit, = get("R800_audit",policy=policy)
        local, = get("R800_jobs",dataset=policy)
        job, = get(run+"_jobs",dataset="qfo")
        signature = set()
        for ep in ("VGNC","SwissTrees","TreeFam-A"):
            points, = get("R800_scores",policy=policy,layer="delivered",endpoint=ep)
            row = submissions.pop((run,ep))
            signature.add(row["pair_sha"])
            require(row["policy"]==policy and parent==audit["job_id"]
                    and row["job"]==job["job"] and row["assessment"]==job["sha256"]
                    and row["local"]==local["sha256"] and row["source"]==prediction["sha256"]==audit["sha"]
                    and row["submitted"]==row["retained"]==audit["delivered_pairs"],
                    "Changed native submission")
            require(all(float(row[k])==float(points[k]) for k in ("precision","recall","f1")),
                    "Different official score")
        require(len(signature)==1,"Multiple submitted products")
        total += int(audit["delivered_pairs"])
    require(not submissions and total==21175750,"Incomplete copy comparison")


def run():
    final_scores.run()
    official_copy()
    lookup_control()
    for module,targets in (
        (stage_ledger,("R649_stages","R649_misses","R649_sources")),
        (factorial_summary,("R531_attribution",)),
        (boundary_table,("R679_envelope",)),
        (confirmation_summary,("R166_clusters","R166_changes","R166_concentration")),
        (sim_compare_report,("R654_contrasts","R654_shared")),
        (sim_loss_report,("R672_losses",)),
        (matched_frontiers,("R669_frequency","R669_deltas")),
        (matched_overlap,("R670_spectrum","R670_overlaps")),
        (aggregate_stability,("R695_estimates","R695_changes","R695_deletions")),
        (specimen_links,("R697_links",)),
        (tier_report,("R701_evidence","R701_conditions")),
        (stage_costs,("R712_inclusive","R712_recovery","R712_diagnostics")),
        (campaign_drift,("R713_drift",)),
        (validation_register,("R719_contrasts",)),
        (precision_balance,("R720b_balance",)),
        (functional_balance,("R721_functional",)),
        (recall_points,("R730_paths",)),
        (reference_influence,("R733_omissions",)),
        (function_summary,("R735_coverage","R735_overlap")),
        (risk_balance,("R738_contrasts",)),
        (length_budget,("R740_limits","R740_evidence","R740_averages")),
        (package_coverage,("R745_tests",)),
        (expansion_summary,("R748_guides","R748_breakdown")),
        (functional_channels,("R774_transitions","R774_channels")),
        (support_balance,("R777_pairs","R777_function")),
        (expansion_policy,("R757_effects",)),
        (expansion_marker_support,("R761_support","R761_splits")),
        (guide_balance,("R763_balance",)),
        (expansion_intervals,("R759_intervals",)),
        (raw_compare,("R829_check",)),
        (second_balance,("R834b_channels","R834b_room",)),
        (second_limits,("R840_limits","R840_summary",)),
        (direct_bound,("R844_summary",)),
        (broad_report,("R707_effects","R707_changes","R707_support",)),
        (dense_inventory,("R753_verified",)),
        (dense_errors,("R755_origins",)),
        (broad_precision,("R765_capacity","R765_overview",)),
        (broad_contributions,("R766_bounds","R766_channels",)),
        (branch_summary,("R787_effects",)),
        (copy_account,("R790_cost","R790_rescue",)),
        (copy_effects,("R794_effects","R794_trees",)),
        (group_limits,("R869_limits","R869_units","R869_guards",)),
        (group_readback,("R871_closure",)),
        (group_examples,("R875_examples",)),
        (profile_scope,("R865_timing","R865_scope",)),
        (group_interaction,("R877_interaction",)),
        (product_effects,("R883_scores","R883_contrasts",)),
        (product_gaps,("R885_losses",)),
        (root_effects,("R887_effects",)),
        (representation_summary,("R784_overview","R784_effects","R784_contrasts",)),
        (representation_audit,("R888_first",)),
        (stock_summary,("R744_exclusions","R744_inventory","R744_observations",)),
        (transfer_products,("R902_contrasts",)),
        (price_check,("R908_checks",)),
        (path_balance,("R905_effects","R905_contributions",)),
        (score_balance,("R901_counts","R901_effects",)),
        (copy_factorial,("R801_effects",)),
        (copy_guide_effects,("R825_effects",)),
        (taxon_sensitivity,("R920_contrasts",)),
        (bridge_panel,("R923_effects","R923_paired","R923_panel",)),
        (bridge_check,("R924_checks",)),
        (joint_omissions,("R942_contrasts","R942_protection",)),
        (omission_check,("R943_checks",)),
        (guide_summary,("R928_panel","R928_stress","R928_effects","R928_work",)),
        (path_effects,("R932_panel","R932_effects","R932_paired",)),
        (tie_effects,("R898_details","R898_effects",)),
        (phase_effects,("R936_panel","R936_effects","R936_paired",)),
        (recovery_margin,("R974_margins",)),
        (margin_certificate,("R975_checks",)),
        (donor_effects,("R940_panel","R940_effects","R940_paired",)),
        (copy_joint,("R817_effects",)),
        (split_limit,("R911_endpoints","R911_levels","R911_limits",)),
        (split_certificate,("R912_checks",)),
        (exchange_summary,("R916_panel","R916_endpoints","R916_effects",)),
        (witness_effects,("R951_panel","R951_effects","R951_paired",)),
        (component_limit,("R954_limits","R954_exposure",)),
        (component_effects,("R955_panel","R955_effects","R955_paired",)),
        (median_effects,("R967_work","R967_panel","R967_effects","R967_paired",)),
        (tree_order_summary,("R972_order","R972_residuals","R972_scope",)),
        (repeat_summary,("R947_effects",)),
        (repeat_alternate_summary,("R958_effects",)),
        (joint_targets,("R989_endpoints","R989_profiles","R989_goals",)),
        (joint_certificate,("R990_checks",)),
        (order_summary,("R985_effects",)),
        (repeat_final_summary,("R987_effects",)),
        (partition_effects,("R993_paths","R993_donors","R993_movements",)),
        (unavoidable_effects,("R997_panel","R997_effects","R997_paired","R997_attrition",)),
        (consequence_effects,("R1002_panel","R1002_effects","R1002_paired","R1002_origins",)),
        (paired_requirements,("R1004_rates","R1004_joint","R1004_patterns",)),
        (requirements_readback,("R1005_checks",)),
        (origin_summary,("R1020_shares","R1020_routes",)),
        (input_summary,("R1025_designs","R1025_inventory",)),
        (yeast_summary,("R1016_effects",)),
        (yeast_composition,("R1028_burden","R1028_strata","R1028_precision",)),
        (release_products,("R977_products",)),
        (startup_cost,("R978_blocks","R978_ratios",)),
        (overlap_units,("R1034_scores","R1034_deltas","R1034_article",)),
        (overlap_check,("R1035_checks","R1035_references",)),
        (guard_receipts,("R998_products","R998_suites",)),
        (anchor_changes,("R1040_changes","R1040_components",)),
        (anchor_intervals,("R1041_intervals","R1041_signs","R1041_scope",)),
        (direct_contrasts,("R1011_outputs","R1011_resources","R1011_ratios",)),
    ):
        replay(module,targets)
        print("Verified",", ".join(targets))
    transfer()
    examples()
    lengths()
    timings()
    simulations()
    print("Verified two 80-case regenerations, 480 readbacks and eight stock installation runs.")
    report_cards.run()
    require(wheel_check.run()==24,"Missing wheel runs")
    print("Verified YGOB and synteny point estimates, 72 timings in two panels and 24 wheel receipts.")


if __name__=="__main__":
    run()
