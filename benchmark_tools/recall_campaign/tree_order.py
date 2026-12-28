"""R969. Cross FastTree row order with token assignment, holding alignment fixed."""
from itertools import product
import os
import shutil
import subprocess
import sys

from Bio.SeqIO.FastaIO import SimpleFastaParser

from common import HERE, REC, digest, read, task_cpus, write
from endpoint_tables import keyed
from report import table
from representation_keys import topology
import tie_runs as tie
from validation_register import records


runs = tie.runs
canonical = runs.sim.canonical
KINDS = tie.KINDS
ARMS = ("control", "recovery")
LOCK = HERE/"TREE_ORDER.md"
DRIVER = "9d915d9856154e91f0391662c9f8ab7ef6638032c46ef6b82fcad4edf7da7984"


def register():
    if task_cpus() != 1 or shutil.disk_usage(REC).free < runs.MIN_FREE or tie.signature() != DRIVER:
        raise ValueError("Unexpected scope, resources or original signature")
    sample = keyed(records("R783_artifacts", mode="phy"), "case", "kind", "arm")
    sham = keyed(records("R897_artifacts", mode="phy", switch="sham"), "case", "kind", "arm")
    cases = sorted({c for c, _, _ in sample})
    if len(sham) != 320 or len(cases) != 80:
        raise ValueError("Missing historical arms")
    census, picked = [], []
    for case in cases:
        changed = False
        for arm in ARMS:
            a, b = sides = [sham[case, k, arm] for k in KINDS]
            for k, s in zip(KINDS, sides, strict=True):
                earlier = sample[case, k, arm]
                if any(s[f] != earlier[f] for f in earlier):
                    raise ValueError("Sham disagrees with R783")
            if any(a[f] != b[f] for f in ("phase", "dataset", "trees", "hits", "edges",
                                           "guide", "candidates", "aligned")):
                raise ValueError("Unfixed inputs")
            discordant = int(a["unrooted"] != b["unrooted"])
            changed |= bool(discordant)
            census.append(dict(case=case, arm=arm, phase=a["phase"], trees=a["trees"],
                               discordant=discordant, matched=a["unrooted"], genes=b["unrooted"]))
        if changed:
            picked.append(case)
    return sham, picked, census


def inventory(path, genes):
    """Return input order explicitly, independently of the partition file order."""
    result = {}
    for file in sorted((path/"gene_trees").glob("*.raw.nwk")):
        tag = file.name.removesuffix(".raw.nwk")
        checkpoint = read(path/"checkpoints"/(tag+".json"))
        if (checkpoint["family_id"] != tag or checkpoint["raw_tree_sha256"] != digest(file)
                or checkpoint["status"] != "complete"):
            raise ValueError("Invalid raw tree checkpoint")
        tokens = {f"g{i:08d}": genes[g] for i, g in enumerate(sorted(checkpoint["genes"]))}
        with (path/"alignments"/(tag+".faa")).open() as stream:
            records = [(tokens[k], s) for k, s in SimpleFastaParser(stream)]
        by_gene = dict(records)
        if (len(records) != len(by_gene) or sorted(by_gene) != sorted(tokens.values())
                or len({len(v) for v in by_gene.values()}) != 1):
            raise ValueError("Invalid aligned rows")
        family = canonical(sorted(by_gene))
        if family in result:
            raise ValueError("Repeated reconciliation")
        result[family] = dict(input=records, token=tokens, tree=topology(file.read_text(), tokens, False))
    return result


def compare(path, remap, tag):
    genes = {v:k for k, v in remap["genes"].items()}
    data = inventory(path/runs.src.PHY, genes)
    leaves = [sorted((g, s.upper()) for g, s in x["input"]) for x in data.values()]
    if (canonical(sorted(leaves)) != tag["aligned"] or len(data) != int(tag["trees"])
            or canonical(sorted(x["tree"] for x in data.values())) != tag["unrooted"]):
        raise ValueError("Unverified alignment or topology")
    return data


def cross(first, second):
    if (dict(first["input"]) != dict(second["input"])
            or set(first["token"]) != set(second["token"])
            or sorted(first["token"].values()) != sorted(second["token"].values())):
        raise ValueError("Alignment or token population differs")
    lookup = {v:k for k, v in second["token"].items()}
    return runs.rep.encode([(lookup[g], sequence) for g, sequence in first["input"]])


def fasttree(folder, exe, cases):
    for row, name in product(KINDS, repeat=2):
        treatment = folder/(row+"-"+name)
        treatment.mkdir(parents=True)
        alignment = treatment/"input.faa"
        with alignment.open("xb") as file:
            file.write(cross(cases[row], cases[name]))
        with (treatment/"tree.nwk").open("xb") as out, (treatment/"run.log").open("xb") as log:
            subprocess.run([exe, "-lg", str(alignment)], stdout=out, stderr=log,
                           env=dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
                                    OPENBLAS_NUM_THREADS="1"), check=True)
        data = (treatment/"tree.nwk").read_text()
        tree = topology(data, cases[name]["token"], False)
        if row == name and tree != cases[row]["tree"]:
            raise ValueError("Original topology not reproduced")
        yield dict(order=row, tokens=name, alignment=digest(alignment), raw=digest(treatment/"tree.nwk"),
                   topology=canonical(tree), follows_order=int(cases[row]["tree"] == tree),
                   follows_tokens=int(cases[name]["tree"] == tree))


def inputs(case, arm, tags):
    result = {}
    headers = {}
    for kind in KINDS:
        tag = tags[case, kind, arm]
        part = tag["dataset"]
        row, = (v for v in runs.panel(int(part[1:])) if runs.rep.identity(v) == case and v["kind"] == kind)
        _, _, remap = runs.rep.audit(row, runs.BASE, runs.INPUTS)
        path = runs.path(runs.BASE/("R896-"+part)/"sham", row, "phy", arm)
        headers[kind] = remap["genes"]
        result[kind] = compare(path/"out", remap, tag)
    a, b = (result[k] for k in KINDS)
    if set(a) != set(b):
        raise ValueError("Different family membership")
    orders = {}
    for f in sorted(a):
        cross(a[f], b[f])
        if a[f]["tree"] != b[f]["tree"]:
            orders[f] = {k: [v for v, _ in result[k][f]["input"]] for k in KINDS}
    return result, orders, headers


def run(label):
    tags, selected, census = register()
    root = runs.BASE/label
    root.mkdir()
    pin = runs.stock.runtime()
    exe = shutil.which("FastTree", path=pin["spec"]["path"])
    if not exe or pin["identity"]["files"][exe] != digest(exe):
        raise ValueError("Different FastTree")
    grid, orders, plans = [], {}, []
    for case, arm in product(selected, ARMS):
        results, differing, headers = inputs(case, arm, tags)
        if not differing:
            raise ValueError("Different exposed cohort between arms")
        before = orders.setdefault(case, {})
        for kind, other in zip(KINDS, reversed(KINDS), strict=True):
            mapping = headers[kind]
            before.setdefault(arm, {})[kind] = [
                [mapping[g] for g in kinds[other]] for kinds in differing.values()]
        for key, sequence in differing.items():
            objects = {k: results[k][key] for k in KINDS}
            if sequence["matched"] == sequence["genes"]:
                raise ValueError("Unchanged row order")
            header = dict(case=case, arm=arm, family=key)
            plan = dict(**header, leaves=len(sequence["matched"]))
            for k in KINDS:
                plan[k+"_order"] = canonical(sequence[k])
                plan[k+"_tree"] = canonical(objects[k]["tree"])
                plan[k+"_tokens"] = canonical(objects[k]["token"])
            plans.append(plan)
            folder = root/case/arm/key
            grid.extend(dict(**header, **r) for r in fasttree(folder, exe, objects))
    if not grid or digest(exe) != pin["identity"]["files"][exe]:
        raise ValueError("Missing contrasts or executable changed")
    write(root/"orders.json", orders)
    for name, data in (("cases", census), ("plans", plans), ("grid", grid)):
        table(root/(name+".tsv"), data)
    write(root/"verified.json", dict(dataset="all", job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__), plan=digest(LOCK), binary=digest(exe), original=DRIVER,
          shams=digest(HERE/"R897_artifacts.tsv"), parent=digest(HERE/"R783_artifacts.tsv"),
          files={k:digest(root/k) for k in ("cases.tsv", "plans.tsv", "grid.tsv", "orders.json")}))


if __name__ == "__main__":
    run(sys.argv[1])
