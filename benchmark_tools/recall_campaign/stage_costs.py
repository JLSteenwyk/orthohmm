"""R712: link control flow and the two recovery contrasts to their measured phases.

The same timer may appear in many rows; a timer is an inclusive envelope, not
an estimate for that row. No causal cost shares assigned to lost or gained pairs.
"""
from itertools import product
from math import isclose

from common import HERE
from endpoint_tables import keyed
from panel import rows
from report import table


PRIMARY = ("parse_encode","prepare_kmer_index","prefilter_candidates","build_profiles_batch",
           "batch_viterbi_multipair_c","batch_estimate_evalues","_filter_significant_indexed")
EXTRA = ("missing_taxon_search","family_recovery")
FAMILY = ("alignment","gene-tree inference","_root_external_gene_tree","reconcile_gene_tree")


def domain(block,stage):
    if block=="recovery":
        if stage not in ("seq_recovery","phy_recovery"):
            raise ValueError("Unknown intervention")
        return stage[:3],"recovery",EXTRA
    if block=="search" or stage in ("significant","bidirectional"):
        return "seq","control",("search",)
    if stage=="connected":
        return "seq","control",()
    if block in ("edge","best") or stage=="would_pass":
        return "seq","control",("network_edges",)
    if stage in ("first_singletons","initial","multipass"):
        return "seq","control",("clustering",)
    if stage in ("profile_hit","profile_floor","expansion","last_singletons","profile","pre_refine"):
        return "seq","control",("profile_expansion",)
    if stage=="seq":
        return "seq","control",("refinement",)
    if stage=="candidate":
        return "phy","control",("phylogeny_candidates",)
    if stage in ("events","root","final"):
        return "phy","control",("phylogeny",)
    raise ValueError("Unknown evidence stage")


def add(timers,names,field):
    return sum(float(timers[n][field]) for n in names) if names else None


def link(r,source,timers):
    mode,arm,names = domain(r["block"],r["stage"])
    case = r["dataset"],mode,arm
    job = source[case]["job_number"]
    selection = {k:timers[job,k] for k in names}
    return dict(**r,mode=mode,arm=arm,job_number=job,cpus=source[case]["cpus"],
                inclusive_timer="+".join(names) if names else None,
                inclusive_wall_s=add(selection,names,"wall_s"),
                inclusive_cpu_s=add(selection,names,"cpu_s"),
                max_stage_rss_bytes=max((int(v["peak_tree_rss"]) for v in selection.values()),default=None))


def recover(base,extra,timers):
    v = {name:timers[extra["job_number"],name] for name in EXTRA}
    equal = ("species","genes","search_candidates","significant_hits","network_edges")
    if (any(base[k]!=extra[k] for k in equal) or not all(
            0<int(extra[b])<=int(extra[a]) for a,b in (("search_candidates","significant_hits"),
                                                     ("recovery_candidates","recovery_significant_hits")))):
        raise ValueError("Unmatched search counts or incompatible units")
    return dict(dataset=extra["study"],mode=extra["mode"],job_number=extra["job_number"],cpus=extra["cpus"],
            primary=int(extra["search_candidates"]),second=int(extra["recovery_candidates"]),
            tested_ratio=int(extra["recovery_candidates"])/int(base["search_candidates"]),
            primary_hits=int(extra["significant_hits"]),second_hits=int(extra["recovery_significant_hits"]),
            cpu_share=add(v,EXTRA,"cpu_fraction"),elapsed_share=add(v,EXTRA,"wall_fraction"),
            second_search_s=float(v["missing_taxon_search"]["wall_s"]),
            family_s=float(v["family_recovery"]["wall_s"]))


def detail(d,m,base,kernels,passes):
    job = base["job_number"]
    v = {k:row for (j,k),row in kernels.items() if j==job}
    search_cpu = add(v,PRIMARY,"process_cpu_s")
    family_total = add(v,FAMILY,"summed_elapsed_s") if m=="phy" else None
    lo = int(base["search_candidates"])
    expansion = int(v["expansion.batch_viterbi_multipair_c"]["scored"])
    short = int(base["high_sensitivity_profile_candidates"])
    graphs = {k:r for (j,k),r in passes.items() if j==job}
    if (int(v["batch_viterbi_multipair_c"]["scored"])!=lo or expansion<short or len(graphs)!=4 or
            int(graphs["pre_refine"]["edges"])!=int(base["network_edges"]) or not
            isclose(add(graphs,graphs,"wall_s"), float(v["execute_leiden"]["summed_elapsed_s"]))):
        raise ValueError("Inconsistent worker budgets")
    row = dict(dataset=d,mode=m,job_number=job,search_instrumented_cpu_s=search_cpu,
            primary_viterbi_fraction=float(v["batch_viterbi_multipair_c"]["process_cpu_s"])/search_cpu,
            primary_prefilter_fraction=float(v["prefilter_candidates"]["process_cpu_s"])/search_cpu,
            all_expansion_scores=expansion,expansion_candidates=short,extra_calibration=expansion-short,
            sum_family_steps_s=family_total)
    for k in FAMILY:
        row[k.replace(" ","_").replace("-","_").strip("_")+"_fraction"] = (
             float(v[k]["summed_elapsed_s"])/family_total if family_total else None)
    return row


def run():
    source = keyed(rows(HERE/"R711_cli.tsv"),"study","mode","arm")
    timers = keyed(rows(HERE/"R711_timers.tsv"),"job_number","stage")
    kernels = keyed(rows(HERE/"R711_kernels.tsv"),"job_number","step")
    passes = keyed(rows(HERE/"R711_passes.tsv"),"job_number","stage")
    inventory = keyed(rows(HERE/"R696_products.tsv"),"dataset","mode","arm")
    baseline = keyed(rows(HERE/"R222_stages.tsv"),"job","stage")
    stages = [link(r,source,timers) for r in rows(HERE/"R649_stages.tsv")]
    costs,details = [],[]
    for key,row in source.items():
        target = inventory[key]
        if any(target[k]!=row[k] for k in ("manifest","cpus","job_number","genes","groups","source")):
            raise ValueError("Receipt mismatch")
    for k,r in baseline.items():
        if any(timers[k][name]!=r[name] for name in ("wall_s","cpu_s","peak_tree_rss")):
            raise ValueError("Timing does not match production")
    for ds,mode in product(("ob","qfo","three","ygob"),("seq","phy")):
        base = source[ds,mode,"control"]
        costs.append(recover(base,source[ds,mode,"recovery"],timers))
        if base["profiled"]=="True":
            details.append(detail(ds,mode,base,kernels,passes))
    if len(stages)!=165 or len(details)!=6 or len(source)!=16:
        raise ValueError("Coverage error")
    table(HERE/"R712_inclusive.tsv",stages)
    table(HERE/"R712_recovery.tsv",costs)
    table(HERE/"R712_diagnostics.tsv",details)


if __name__=="__main__":
    run()
