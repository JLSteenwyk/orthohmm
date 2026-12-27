"""R744. Separate archived inputs, copied checkpoints and independently computed products."""
from itertools import product
from re import fullmatch

from common import HERE
from endpoint_tables import keyed
from report import table
from specimen_links import expect
from validation_register import MODES, records


STUDIES = ("ob", "three", "ygob", "qfo")
STAGES = ("initial", "multipass", "profile", "pre_refine")


def layers(ds, n, panel):
    planned = "R001_and_between_modes" if ds in ("ob", "three", "qfo") else "between_modes"
    if tuple(r["phase"] for r in panel) != STAGES:
        raise ValueError("Missing or reordered graph")
    for row in panel:
        if (not fullmatch(r"[0-9a-f]{64}", row["membership"]) or row["comparison"] != planned
                or not 0 < int(row["groups"]) <= n or int(row["edges"]) <= 0):
            raise ValueError("Invalid partition receipt")
    # R711 retained edge counts from the instrumented control runs on three full inputs.
    traced = records("R711_passes", study=ds)
    if ds not in ("ob4", "ob"):
        bypass = keyed(traced,"mode","stage")
        if (set(bypass) != set(product(MODES, STAGES)) or any(
                bypass[m,r["phase"]]["edges"] != r["edges"] for m in MODES for r in panel)):
            raise ValueError("Graph size mismatch")
    elif traced:
        raise ValueError("Unexpected telemetry")
    return dict(phase_checks=len(panel), archived_partitions=len(panel) if planned.startswith("R001") else 0,
                control_edge_counts=len(traced), last_edges=panel[-1]["edges"])


def tally(r, total):
    # "local_files" includes rewritten checkpoint arrays and copied unrooted gene trees.
    # Evidence is separately hashed in R696. Do not count it as part of this inventory.
    trees, external, local = (int(r[k]) for k in ("checkpoints", "read_from_source", "local_files"))
    if (external != 2*trees or local+external != int(total) or
            (trees > 0) != (r["mode"] == "phy") or trees < 0 or local < 8 + 3*trees):
        raise ValueError("Wrong inventory or cache accounting")
    return dict(files=local+external, archived_fasta_msa=external,
                local_files=local, reused_raw_trees=trees, new_rooted_and_reconciled=2*trees)


def check(label, studies):
    results = keyed(records(label+"_replay"),"dataset","mode")
    passes = records(label+"_layers")
    jobs = keyed(records(label+"_jobs"),"dataset")
    stock, = {r["stock"] for r in records("R726_replay")}
    if (set(results) != set(product(studies, MODES)) or len(passes) != len(STAGES)*len(studies)
            or set(jobs) != {(d,) for d in studies}):
        raise ValueError("Incomplete replay")
    out = []
    for ds in studies:
        a, b = (results[ds,m] for m in MODES)
        expect(b,a,"genes stock search edges")
        summary = layers(ds,int(a["genes"]),[r for r in passes if r["dataset"]==ds])
        for row in (a, b):
            mode = row["mode"]
            prior, = records("R696_products",dataset=ds,mode=mode,arm="recovery")
            expect(row,prior,"source genes search edges membership pairs events tree evidence scientific_files",
                   orthogroups="groups")
            if (stock != row["stock"] or row["scope"] != "postsearch_stock_cached_unrooted_only"
                    or not 0 <= int(row["singletons"]) <= int(row["orthogroups"]) <= int(row["genes"])):
                raise ValueError("Wrong binary, scope or count")
            if ds != "ob4":
                ledger, = records("R222_ledger",dataset=ds,mode=mode)
                expect(row,ledger,"orthogroups genes singletons",source="experiment")
            out.append(dict(dataset=ds,mode=mode,job=jobs[ds,]["job"],source=prior["source"],
                            series=label,observer=int(label=="R836"),primary_checkpoint=prior["search"],
                            source_job=prior["job_number"],genes=row["genes"],orthogroups=row["orthogroups"],
                            singletons=row["singletons"],**summary,**tally(row,prior["file_count"])))
    return out


def incomplete():
    a, = records("R808_boundary")
    b, = records("R835_boundary")
    c, = records("R890b_boundary")
    expect(c,a,"dataset source_seq source_phy seq_files seq_product passes phy_search phy_edges "
           "phy_merges phy_seeds phy_candidates stock worker")
    layers("qfo",int(records("R696_products",dataset="qfo",mode="seq",arm="recovery")[0]["genes"]),
           records("R890b_layers"))
    seq, = records("R696_products", dataset="qfo", mode="seq", arm="recovery")
    phy, = records("R696_products", dataset="qfo", mode="phy", arm="recovery")
    changes = keyed(records("R835_changes"), "field")
    if ({k for (k,), r in changes.items() if int(r["delta"])} !=
            {"recovery_significant_hits","recovery_family_links"} or
            any(int(r["observed"])-int(r["expected"])!=int(r["delta"]) for r in changes.values())
            or a["worker"]!=b["worker"] or a["stock"]!=b["stock"]
            or a["phy_edges"]!=phy["edges"] or a["source_phy"]!=phy["source"]
            or a["source_seq"]!=seq["source"] or b["source"]!=seq["source"]):
        raise ValueError("Unconfirmed QfO attempt")
    for label, r, stage, status, product, search in (
            ("R743a",a,"phy_worker","incomplete",a["seq_product"],a["phy_search"]),
            ("R743b",b,"seq_counters","excluded",b["product"],b["primary"]),
            ("R836",c,"phy_repeat_score","incomplete",c["seq_product"],c["phy_search"])):
        job, = records(label+"_jobs")
        if (r["dataset"]!="qfo" or job["status"]=="0" or r["attempt"]!=job["job"]
                or r["parent"]!=job["sha256"] or r["diagnosis"]!="unresolved"
                or r["status"]!=status or product!=seq["scientific_files"]
                or search!=seq["search"] or r["seq_files"]!=seq["file_count"]):
            raise ValueError("Failure evidence differs")
        yield dict(series=label, job=r["attempt"], stage=stage, diagnosis=r["diagnosis"],
                   seq_matching_files=r["seq_files"], eligible_pair=0,
                   hit_change=None if r is not b else changes["recovery_significant_hits",]["delta"],
                   link_change=None if r is not b else changes["recovery_family_links",]["delta"])


def observer(total, detail, base):
    metrics = ("tested","matching","choices","score_differences","evalue_differences",
               "passed","shared","lost","gained")
    if (len(detail)!=int(total["blocks"]) or total["blocks"]!=base["blocks"] or
            any((r["block"],r["mode"])!=(str(i),total["mode"]) for i,r in enumerate(detail))
            or any(sum(int(r[k]) for r in detail)!=int(total[k]) for k in metrics)):
        raise ValueError("Incomplete secondary observations")
    for r in detail:
        if (any(int(r[k])<0 for k in metrics) or int(r["shared"])+int(r["gained"])!=int(r["passed"])
                or int(r["matching"])<int(r["shared"]) or int(r["matching"])>int(r["tested"])
                or int(r["tested"])-int(r["matching"])>int(r["choices"])):
            raise ValueError("Invalid shared proposals")
    if (total["tested"]!=base["proposals"] or total["passed"]!=base["positive"]
            or int(total["shared"])+int(total["lost"])!=int(base["positive"])):
        raise ValueError("Unexpected significant hit counts")
    return dict(mode=total["mode"], **{k:int(total[k]) for k in metrics},
                nomination_equal=int(not int(total["choices"])),
                significant_set_equal=int(not (int(total["lost"]) or int(total["gained"]))))


def run():
    initial = check("R742c",("ob4",))+check("R743",STUDIES[:-1])
    failures = list(incomplete())
    if len({r["job"] for r in failures})!=3:
        raise ValueError("Duplicate excluded job")
    proof, = records("R890b_boundary")
    base, = records("R810_parity")
    counts, = records("R889b_counts")
    observed = []
    for name, mode in (("R837a","seq"),("R837b","phy")):
        total, = records(name+"_parity")
        row = observer(total,records(name+"_blocks"),base)
        if total["hits"] != proof[mode+"_hits"] or row["mode"] != mode:
            raise ValueError("Partial observations not linked to incomplete attempt")
        if mode == "phy":
            expect(counts,total,"",compared="tested",accepted="passed",different="score_differences")
            if (counts["scalar_reference"]!=counts["different"] or
                    counts["duplicate_conflict"]!="1" or not int(counts["significant"])):
                raise ValueError("Changed score audit")
        observed.append(dict(series="R836",job=proof["attempt"],eligible_pair=0,
                             significant_score_changes=int(counts["significant"]) if mode=="phy" else 0,
                             **row))
    table(HERE/"R744_inventory.tsv",initial)
    table(HERE/"R744_exclusions.tsv",failures)
    table(HERE/"R744_observations.tsv",observed)


if __name__ == "__main__":
    run()
