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
                            source_job=prior["job_number"],genes=row["genes"],orthogroups=row["orthogroups"],
                            singletons=row["singletons"],**summary,**tally(row,prior["file_count"])))
    return out


def run():
    table(HERE/"R744_inventory.tsv",check("R742c",("ob4",))+check("R743",STUDIES))


if __name__ == "__main__":
    run()
