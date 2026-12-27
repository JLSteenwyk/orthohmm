"""R865. Reconcile all file x matrix tests; show exact scope of the profile timing."""
from itertools import product
from math import isfinite
from re import fullmatch

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import MODES, records


STUDIES = ("ob", "ygob", "three", "qfo")
MATRICES = tuple(sorted("BLOSUM45 BLOSUM50 BLOSUM62 BLOSUM80 BLOSUM90 PAM30 PAM70 PAM120 PAM240 WAG LG".split()))
TIMES = ("stock_wall", "stock_cpu", "sentinel_wall", "sentinel_cpu")
COUNTS = ("genes", "residues", "unknown", "blocks")


def totals(ds, panel, sources, genes, matrices=MATRICES):
    runs = keyed(panel, "file", "matrix")
    files = keyed(sources, "filename")
    if (not files or set(runs) != set(product((file for file, in files), matrices))
            or any(r["study"] != ds for r in panel)):
        raise ValueError("Missing file or matrix")
    for i, (file,) in enumerate(sorted(files)):
        source = files[file,]["sha256"]
        baseline = runs[file, matrices[0]]
        residues, unknown, blocks, n = (int(baseline[k]) for k in ("residues", "unknown", "blocks", "genes"))
        if not 0 <= unknown <= residues or not 0 < blocks <= n <= residues:
            raise ValueError("Invalid counts")
        for j, name in enumerate(matrices):
            r = runs[file, name]
            if (r["source"] != source or any(r[k] != baseline[k] for k in (*COUNTS, "encoded"))
                    or any(not fullmatch("[0-9a-f]{64}", r[k]) for k in ("profiles","source","encoded"))):
                raise ValueError("Different inputs or missing digest")
            if (int(r["stock_first"]) != (blocks + 1 - (i+j)%2)//2 or
                    not all(isfinite(float(r[k])) and float(r[k]) > 0 for k in TIMES)):
                raise ValueError("Order or timer mismatch")
    counts = {k: sum(int(runs[file, matrices[0]][k]) for file, in files) for k in COUNTS}
    if counts["genes"] != genes:
        raise ValueError("Different FASTA count")
    for m in (*matrices, "all"):
        selected = [r for r in panel if m == "all" or r["matrix"] == m]
        times = {k: sum(float(r[k]) for r in selected) for k in TIMES}
        yield dict(study=ds, matrix=m, files=len(files), **counts,
                   matrix_tests=len(selected), tested_blocks=sum(int(r["blocks"]) for r in selected),
                   stock_first=sum(int(r["stock_first"]) for r in selected), **times,
                   wall_ratio=times["sentinel_wall"]/times["stock_wall"],
                   cpu_ratio=times["sentinel_cpu"]/times["stock_cpu"])


def fractions(kernels, cli):
    original = keyed(cli, "study", "mode")
    with_timing = {k for k, r in original.items() if r["profiled"] == "True"}
    subset = keyed(kernels, "study", "mode")
    if set(subset) != with_timing or with_timing != set(product(STUDIES[1:], MODES)):
        raise ValueError("Incomplete profiled pairs")
    for (ds,m), k in sorted(subset.items()):
        r = original[ds,m]
        if (any(k[col] != r[col] for col in ("job_number", "source", "arm", "cpus"))
                or k["source"] != "e5c44d89" or k["arm"] != "control" or int(k["calls"]) <= 0
                or not 0 < float(k["process_cpu_s"]) <= float(r["cpu_s"]) < float("inf")):
            raise ValueError("CPU denominators must be from the same profiled jobs")
        yield dict(study=ds, mode=m, job=r["job_number"], calls=k["calls"],
                   profile_cpu_s=k["process_cpu_s"], control_cpu_s=r["cpu_s"],
                   share=float(k["process_cpu_s"])/float(r["cpu_s"]))


def run():
    inventory = records("R864_inventory")
    if {r["study"] for r in inventory} != set(STUDIES):
        raise ValueError("Wrong inputs")
    rows = []
    for ds in STUDIES:
        ref, = records("R696_products", dataset=ds, mode="seq", arm="recovery")
        rows.extend(totals(ds, [r for r in inventory if r["study"]==ds],
                           records("R696_inputs", dataset=ds), int(ref["genes"])))
    scope = list(fractions(records("R711_kernels", step="build_profiles_batch"),
                           records("R711_cli", arm="control")))
    table(HERE/"R865_timing.tsv", rows)
    table(HERE/"R865_scope.tsv", scope)


if __name__ == "__main__":
    run()
