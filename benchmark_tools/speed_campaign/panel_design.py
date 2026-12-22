"""Balanced timing blocks and descriptive, within-block contrasts."""
import argparse
import json
from pathlib import Path
from statistics import median

from panel_run import METHODS, MEMORY, CORES, resources, check_timing_settings, command_for
from panel_check import validate
from panel_stability import differences
from profile_cli import digest, inputs


SIZES = (4, 8, 12)
HEAD_TO_HEAD = ("new-seq", "of-seq", "of-phy", "new-phy")
CONTRASTS = (("of-phy", "new-seq"), ("of-phy", "new-phy"),
             ("base-seq", "new-seq"), ("base-phy", "new-phy"))
OUTPUT_KEYS = ("partition", "mcl", "pairs", "events", "tree", "scientific_files",
               "pair_set", "rooted_topology")


def order(size, block, head_to_head=False):
    if head_to_head:
        # Four-treatment Williams square. Rotate the missing position
        # over sizes for the three-replicate design.
        shift = (block + SIZES.index(size)) % 4
        return [HEAD_TO_HEAD[(i+shift) % 4] for i in (0, 1, 3, 2)]
    # Williams rows. Use alternating rows in the first three blocks, and
    # complementary rows in blocks 4-6 to cover every position if extended.
    shift = ((0, 2, 4, 1, 3, 5)[block] + SIZES.index(size)) % 6
    return [METHODS[(index+shift) % 6] for index in (0, 1, 5, 2, 4, 3)]


def schedule(blocks, head_to_head=False):
    if blocks not in (3, 6):
        raise ValueError("Expect three initial blocks or six after extension")
    plan = []
    for block in range(blocks):
        for i in range(len(SIZES)):
            size = SIZES[(i+block) % len(SIZES)]
            for method in order(size, block, head_to_head):
                plan.append(dict(size=size, block=block+1, method=method,
                                 directory=f"b{block+1}-{size:02d}-{method}"))
    return plan


def stats(values):
    return dict(median=median(values), minimum=min(values), maximum=max(values),
                mad=median(abs(x-median(values)) for x in values), observations=values)


def summarize(rows, head_to_head=False):
    methods = HEAD_TO_HEAD if head_to_head else METHODS
    contrasts = (("of-phy", "new-seq"), ("of-phy", "new-phy"),
                 ("of-seq", "new-seq")) if head_to_head else CONTRASTS
    keys = {(r["size"], r["block"], r["method"]): r for r in rows}
    if len(rows) != len(keys) or not rows:
        raise ValueError("Empty or duplicate runs")
    blocks = sorted({r["block"] for r in rows})
    sizes = sorted({r["size"] for r in rows})
    if blocks not in ([1, 2, 3], [1, 2, 3, 4, 5, 6]):
        raise ValueError("Unbalanced replicates")
    if set(keys) != {(s, b, m) for s in sizes for b in blocks for m in methods}:
        raise ValueError("Incomplete timing block")
    results = {}
    for size in sizes:
        metrics, ratios = {}, {}
        for method in methods:
            values = [keys[size, b, method] for b in blocks]
            metrics[method] = {k: stats([r[k] for r in values]) for k in
                               ("wall_s", "cpu_s", "peak_anon_bytes", "peak_rss_bytes",
                                "task_memory_peak_bytes", "other_busy_cores", "busy_siblings",
                                "utilization")}
            signatures = {tuple(r.get(k) for k in OUTPUT_KEYS) for r in values}
            metrics[method]["consistent_outputs"] = len(signatures) == 1
            metrics[method]["varying_outputs"] = [
                key for key in OUTPUT_KEYS if len({r.get(key) for r in values}) > 1]
            if head_to_head and method.startswith("new-"):
                metrics[method]["baseline_differences"] = {
                    r["block"]: r["baseline_differences"] for r in values}
            if "distinct_pairs" in values[0]:
                metrics[method]["distinct_pairs"] = stats([r["distinct_pairs"] for r in values])
            for key in ("stages_elapsed_s", "stages_wall_s"):
                if key in values[0]:
                    metrics[method][key] = {stage: stats([r[key][stage] for r in values])
                                            for stage in values[0][key]}
        for ref, candidate in contrasts:
            def relative(field):
                return [keys[size, b, ref][field] / keys[size, b, candidate][field]
                        for b in blocks]
            wall = stats(relative("wall_s"))
            reversal = wall["minimum"] <= 1 <= wall["maximum"]
            close = abs(wall["median"] - 1) <= 0.1 + 1e-12
            memory = stats([1/x for x in relative("peak_anon_bytes")])
            ratios[f"{ref}/{candidate}"] = dict(wall=wall, candidate_over_ref_anon=memory,
                check_memory=ref.startswith("base-") and memory["median"] > 1.05,
                need_three_more=len(blocks) == 3 and (reversal or close))
        # Differences flag an accuracy review, never drop a timing based on outcome.
        checks = {}
        for ref, candidate in (("base-seq", "new-seq"), ("base-phy", "new-phy"),
                               ("of-seq", "of-phy")):
            if ref not in methods:
                continue
            fields = ("mcl",) if ref == "of-seq" else OUTPUT_KEYS
            checks[f"{ref}/{candidate}"] = {
                k: [b for b in blocks if keys[size, b, ref].get(k) != keys[size, b, candidate].get(k)]
                for k in fields if any(k in keys[size, b, m] for b in blocks for m in (ref, candidate))}
        results[size] = dict(methods=metrics, contrasts=ratios, mismatched_blocks=checks)
    return results


def recheck(folder, method, expected, evidence):
    if {p.name: digest(p) for p in (folder/"input").iterdir()} != expected:
        raise ValueError(f"Staged inputs changed: {folder}")
    if validate(folder, method) != evidence:
        raise ValueError(f"Output evidence changed: {folder}")


def recheck_resources(folder, timing, meta):
    samples = folder/"samples.jsonl"
    peers = meta["sibling_cpus"]
    if (len(set(peers)) != CORES or len(peers) != CORES or set(peers).intersection(meta["cpus"])
            or len(meta["cpus"]) != CORES):
        raise ValueError("Expected 32 separate SMT pairs on the Threadripper")
    if digest(samples) != timing["samples_sha256"]:
        raise ValueError("Resource trace changed")
    with samples.open() as stream:
        observed = resources([json.loads(line) for line in stream],
                             json.loads((folder/"clocks.json").read_text()))
    if any(timing[k] != v for k,v in observed.items()):
        raise ValueError("Resource summary does not match samples")


def verify_frozen_run(folder, meta, freeze):
    spec, identity = freeze["spec"], freeze["identity"]
    method = meta["method"]
    family = method.split("-")[0]
    prefix = Path(spec[family])
    executable = prefix/"bin/orthofinder" if family == "of" else spec["python"]
    strategy = spec["gene_strategy"] if method == "new-phy" else "auto"
    aligner = spec["famsa"] if spec["famsa"] and method == "new-phy" else "mafft"
    expected = command_for(method, folder.resolve(), executable, aligner, gene_strategy=strategy)
    if meta["command"] != expected or meta["gene_strategy"] != strategy:
        raise ValueError("Command differs from timing freeze")
    if (meta["code"] != identity["builds"][family] or not meta["tools"]
            or str(executable) not in meta["tools"]
            or not meta["tools"].items() <= identity["files"].items()):
        raise ValueError("Software differs from timing freeze")
    if family != "of" and (meta["package"] != str(prefix/"orthohmm")
                            or meta["environment"]["PYTHONPATH"] != str(prefix)):
        raise ValueError("Different application prefix")
    if family == "new" and spec.get("head_to_head"):
        core, = (prefix/"leidenalg").glob("_c_leiden*.so")
        if meta.get("leiden") != dict(extension=str(core), sha256=identity["builds"]["leiden"][core.name],
                                      versions=["0.11.0", "1.0.0", "1.0.0"]):
            raise ValueError("Different Leiden runtime")


def read_runs(archive, root, blocks):
    freeze = json.loads((root/"freeze.json").read_text())
    checksum = digest(root/"freeze.json")
    attempts = [json.loads(p.read_text()) for p in (root/"jobs").glob("*.json")]
    receipts = {a["job"]:a for a in attempts}
    if (len(receipts) != len(attempts) or any(a["freeze"] != checksum for a in attempts)
            or Path(freeze["spec"]["archive"]) != archive.resolve()):
        raise ValueError("Inconsistent submission receipts or timing freeze")
    sources = {n: inputs(archive, n)[1] for n in SIZES}
    if {str(n):v for n,v in sources.items()} != freeze["inputs"]:
        raise ValueError("Different frozen inputs")
    if not sources[4].items() < sources[8].items() < sources[12].items():
        raise ValueError("Proteomes are not nested")
    rows, builds, settings, jobs = [], {}, {}, set()
    last = 0
    for index, row in enumerate(schedule(blocks, freeze["spec"].get("head_to_head", False))):
        folder = root / row["directory"]
        def read(name):
            return json.loads((folder / (name+".json")).read_text())
        meta, timing, evidence = read("manifest"), read("resources"), read("validation")
        if receipts.get(meta["job"], {}).get("index") != index:
            raise ValueError("Missing or misordered submission")
        verify_frozen_run(folder, meta, freeze)
        if (meta["diagnostic"] or meta["method"] != row["method"] or meta["size"] != row["size"]
                or meta["inputs"] != sources[row["size"]] or meta["job"] in jobs
                or len(set(meta["cpus"])) != CORES or meta["memory_limit"] != MEMORY
                or meta["host"].split(".")[0] != "bizon" or meta["launch_time"] < last
                or timing["exit"] or timing["oom_kills"] or timing["affinity_violations"]
                or timing["wall_s"] <= 0 or timing["peak_anon_bytes"] <= 0):
            raise ValueError(f"Invalid timing receipt: {folder}")
        if not evidence["genes"] or not evidence["groups"]:
            raise ValueError(f"Missing evidence for {folder}")
        recheck_resources(folder, timing, meta)
        recheck(folder, row["method"], meta["inputs"], evidence)
        check_timing_settings(folder, meta)
        if freeze["spec"].get("head_to_head") and row["method"].startswith("new-"):
            drift = differences(freeze["references"], row, folder)
            if read("stability") != {"differences": drift}:
                raise ValueError("Changed baseline comparison")
            evidence["baseline_differences"] = drift
        job = meta["job"]
        jobs.add(job)
        last = meta["launch_time"] + timing["wall_s"]
        if meta["runner"] != digest(Path(__file__).with_name("panel_run.py")):
            raise ValueError("Runner changed since measurement")
        family = row["method"].split("-")[0]
        if builds.setdefault(family, meta["code"]) != meta["code"]:
            raise ValueError("Changed software in a frozen comparison")
        signature = dict(command=[arg.replace(str(folder.resolve()), "<RUN>") for arg in meta["command"]],
                         environment={key: val.replace(str(folder.resolve()), "<RUN>")
                                      for key, val in meta["environment"].items()},
                         tools=meta["tools"], host=meta["host"], kernel=meta["kernel"],
                         model=meta["cpu_model"])
        if settings.setdefault(row["method"], signature) != signature:
            raise ValueError("Changed command, tools, environment or timing host")
        rows.append(dict(**row, job=job, **timing, **evidence))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--blocks", type=int, default=3, choices=(3, 6))
    p.add_argument("--head-to-head", action="store_true")
    p.add_argument("--summarize", type=Path, nargs=2, metavar=("ARCHIVE", "ROOT"))
    args = p.parse_args()
    data = schedule(args.blocks, args.head_to_head)
    if args.summarize:
        head = json.loads((args.summarize[1]/"freeze.json").read_text())["spec"].get("head_to_head", False)
        data = summarize(read_runs(*args.summarize, args.blocks), head)
    print(json.dumps(data, indent=2))
