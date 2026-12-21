"""Run or independently read back four CLI arms for paired simulation cases."""
import argparse
import json
import os
from pathlib import Path
import shutil
import sys

from audit_simulation_inputs import DEVELOPMENT, read_frozen, input_universe, VARIABLE_SEEDS
from confirmation import RESERVED, checked, verify_review
from paired_simulations import MODES, BUILDS, CONDITIONS, summarize
from canonical_alignment import families as alignment_inventory
from panel_check import oh_check, partition_hash
from panel_run import check_cli_settings, command_for
from protected_markers import marker_hashes
from profile_cli import summarize as trace
from simulation_policies import UPSTREAM
from simulation_screen import SEQUENCE_METHOD, METHOD, failure, save, score, pin_cores
from simulation_sequence import DRIVER, digest, launch, read, source_code


def prepared(row, evidence):
    truth = read_frozen(Path(row["truth"]), evidence["truth"])
    directory = Path(row["input"])
    if {str(p):digest(p) for p in directory.iterdir()} != evidence["inputs"]:
        raise ValueError("Changed simulation files")
    records = [dict(item, absolute_path=str(directory.parent/item["path"]))
               for item in (truth["prepared_inputs"] if "prepared_inputs" in truth else truth["inputs"])]
    if {r["absolute_path"]:r["sha256"] for r in records} != evidence["inputs"]:
        raise ValueError("Unverified input in truth record")
    owners, species = input_universe(records, truth)
    if len(species) != evidence["species"] or len(owners) != evidence["lengths"]["verified_sequences"]:
        raise ValueError("Wrong input universe")
    return records, owners, species, truth


def check_flags(root, method, flags, strategy="auto"):
    expected = command_for(method, root, sys.executable, "mafft", gene_strategy=strategy)[3:]
    expected[expected.index("-c")+1] = "4"
    # The profile driver places the canonical order flag after the metrics path.
    idx = expected.index("--search_result_order")
    selector = expected[idx:idx+2]
    del expected[idx:idx+2]
    idx = expected.index("--metrics_json")+2
    expected[idx:idx] = selector
    if flags != expected:
        raise ValueError("Unexpected simulation command")


def alignment_checks(root, strategy, meta, species):
    trees = root/"out/orthohmm_phylogeny"
    provenance = read(trees/"provenance_manifest.json")
    markers = marker_hashes(trees, provenance, set(species))
    # Validates sequence IDs, rectangular alignments and ungapped residues.
    aligned = alignment_inventory(trees)
    commands = {}
    for name in aligned:
        source = trees/name
        marker = name.startswith("species_tree_inference/")
        role = "species-tree family alignment" if marker else "alignment"
        flags = ["--auto"] if marker or strategy == "auto" else ["--retree", "2", "--maxiterate", "2"]
        commands[role, source.stem] = [meta["aligner"], "--thread", "1", *flags, "--anysymbol", str(source)]
        if not marker:
            commands["gene-tree inference", source.stem+".raw"] = [
                meta["tree_builder"], "-lg", str(trees/"alignments"/source.name)]
    commands["species-tree inference", "species_tree.raw"] = [
        meta["tree_builder"], "-lg", str(trees/"species_tree_inference/species_tree_alignment.faa")]
    for path in (root/"trace").glob("*.jsonl"):
        with path.open() as stream:
            for line in stream:
                row = json.loads(line)
                if "family" in row or "command" in row:
                    if commands.pop((row["stage"], row["family"]), None) != row["command"]:
                        raise ValueError("Unexpected or duplicate alignment or tree command")
    if commands:
        raise ValueError("Missing alignment or tree command")
    return dict(markers=partition_hash(sorted(markers.items())),
                alignment_inputs=partition_hash(sorted((k,v[0]) for k,v in aligned.items())))


def read_arm(root, arm, build, data, code, strategy, tools):
    records, owners, species, truth = data
    manifest = read(root/"manifest.json")
    expected = {Path(r["absolute_path"]).name:r["sha256"] for r in records}
    if (manifest["inputs"] != expected or any(manifest[k] != v for k,v in build.items())
            or {p.name:digest(p) for p in (root/"input").iterdir()} != expected
            or manifest["python"] != sys.executable or len(set(manifest["cpus"])) != 4
            or "trial" in manifest):
        raise ValueError("Unexpected simulation build, inputs or override")
    check_flags(root, arm, manifest["flags"], strategy)
    phy = arm.endswith("-phy")
    metrics = read(root/"metrics.json")
    meta = metrics["metadata"]
    if (metrics["command"] != [sys.executable, "orthohmm", *manifest["flags"]]
            or metrics["status"] != ("failed" if code else "complete")):
        raise ValueError("CLI metrics do not match the recorded invocation")
    settings = dict(method=arm, tools=tools, gene_strategy=strategy)
    check_cli_settings(root, settings, 4, marker_failure=bool(code))
    if phy and {meta["aligner"], meta["tree_builder"]} != tools.keys():
        raise ValueError("Unexpected phylogeny software")
    result = trace(root/"trace", len(species))
    if (not result["raw_scores"] or not result["expansion"]
            or {r["query"] for r in result["comparisons"]} != set(expected)):
        raise ValueError("Missing search evidence")
    work = root/"out/orthohmm_working_res"
    files = [work/"orthohmm_edges.txt", *(work/"high_sensitivity_checkpoint"/f for f in
            ("hit_queries.npy","hit_scores.npy","hit_targets.npy","gene_names.txt","gene_to_species.npy"))]
    upstream = {k:result[k] for k in ("comparisons","raw_scores","expansion")}
    upstream["graph"] = {p.name:digest(p) for p in files}
    families = {k:digest(work/k) for k in UPSTREAM} if phy else None
    if code != 0:
        if not phy:
            raise ValueError("Seq did not complete")
        outcome = failure(code, root.with_suffix(".log").read_text())
    else:
        if result != read(root/"profile.json"):
            raise ValueError("Altered profile trace")
        checks = oh_check(root, phy, set(owners))
        checks.pop("stages_wall_s")
        if phy:
            checks.update(alignment_checks(root, strategy, meta, species))
        outcome = dict(status="complete", checks=checks,
                       score=score(root/"out", truth, owners, species, METHOD if phy else SEQUENCE_METHOD))
    return outcome, upstream, families


def run_case(folder, row, evidence, spec, builds, index, readback, tools):
    item = dict(condition=row["condition"], seed=row["seed"], status=evidence["status"])
    if item["status"] == "inapplicable":
        return dict(item, reason=evidence["reason"])
    data = prepared(row, evidence)
    if not readback:
        folder.mkdir()
    arms = [b+"-"+m for m in MODES for b in BUILDS]
    if index % 2:
        arms.reverse()
    results = {}
    first = families = None
    for arm in arms:
        build, mode = arm.split("-")
        strategy = spec["gene_strategy"] if arm == "new-phy" else "auto"
        path = folder/arm
        if not readback:
            code = launch(Path(spec["archive"]), Path(spec[build]), path, data[0],
                          mode=mode, path=spec["path"], gene_strategy=strategy)
            save(folder/(arm+".json"), dict(exit=code, log=digest(path.with_suffix(".log"))))
        record = read(folder/(arm+".json"))
        if digest(path.with_suffix(".log")) != record["log"]:
            raise ValueError("Changed process log")
        outcome, upstream, candidates = read_arm(path, arm, builds[build], data, record["exit"],
                                                 strategy, tools)
        if first is not None and first != upstream:
            raise ValueError("Search, expansion or graph differs between arms")
        first = upstream
        if candidates:
            if families is not None and candidates != families:
                raise ValueError("Different candidate families or constraints")
            families = candidates
        results[arm] = outcome
    for mode in MODES:
        before, after = (results[b+"-"+mode] for b in BUILDS)
        if before["status"] != "complete" or after["status"] != "complete":
            continue
        if mode == "seq" or spec["gene_strategy"] == "auto":
            if before != after:
                raise ValueError("Changed exact predictions")
        elif any(before["checks"][k] != after["checks"][k] for k in ("markers", "alignment_inputs")):
            raise ValueError("Changed markers, species tree or gene family inputs")
    result = dict(item, arms=results, truth=evidence["truth"], families=families,
                  comparisons=len(first["comparisons"]),
                  candidates=sum(r["count"] for r in first["comparisons"]),
                  hits=sum(r["kept"] for r in first["comparisons"]))
    if readback:
        if read(folder/"checked.json") != result:
            raise ValueError("Simulation receipt changed")
    else:
        save(folder/"checked.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("panel", "inventory", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("inventory_sha256")
    parser.add_argument("--development", nargs=2, type=Path, metavar=("BASE","NEW"))
    parser.add_argument("--development-strategy", choices=("auto", "retree2"))
    parser.add_argument("--indices", nargs="+", type=int)
    parser.add_argument("--read", action="store_true")
    args = parser.parse_args()
    panel, dest = args.panel.resolve(), args.output.resolve()
    evidence = read_frozen(args.inventory, args.inventory_sha256)
    manifest = read_frozen(panel/"manifest.json", evidence["manifest"])
    if args.development:
        if evidence["manifest"] != DEVELOPMENT:
            raise ValueError("Not the development panel")
        seeds = VARIABLE_SEEDS
        spec = dict(archive=str(panel), path=os.environ["PATH"],
                    gene_strategy=args.development_strategy or "auto",
                    base=str(args.development[0].resolve()), new=str(args.development[1].resolve()))
    else:
        if (manifest["panel_variant"] != "speed_confirmation_v1" or args.indices
                or args.development_strategy):
            raise ValueError("Expected the complete confirmation panel")
        identity = manifest["confirmation"]
        review = identity["review"]
        if (panel != Path(identity["timing"])/"confirmation" or
                identity["protocol_sha256"] != digest(Path(__file__).with_name("PROTOCOL.md"))):
            raise ValueError("Wrong confirmation panel")
        freeze = checked(panel.parent, review["timing_sha256"])
        verify_review(review, freeze)
        seeds = RESERVED
        spec = freeze["spec"]
        if (spec["python"] != sys.executable or spec["famsa"]
                or spec["gene_strategy"] not in ("auto", "retree2")):
            raise ValueError("Unsupported timing freeze")
    tools = {str(p):digest(p) for p in (Path(shutil.which(name, path=spec["path"])).resolve()
                                      for name in ("mafft", "FastTree"))}
    if not args.development and not tools.items() <= freeze["identity"]["files"].items():
        raise ValueError("Phylogeny tools differ from timing freeze")
    rows = {f"{r['condition']}_{r['seed']}":r for r in manifest["datasets"]}
    labels = [f"{c}_{s}" for s in seeds for c in CONDITIONS]
    if (set(labels) != rows.keys() or rows.keys() != evidence["cases"].keys()
            or len(rows) != len(manifest["datasets"]) or evidence["history_pairs"] != 20):
        raise ValueError("Unexpected paired inventory")
    indices = args.indices or list(range(len(labels)))
    if len(set(indices)) != len(indices) or not set(indices) <= set(range(len(labels))):
        raise ValueError("Unexpected case selection")
    builds = {k: source_code(Path(spec[k])) for k in BUILDS}
    if builds["base"]["code"] == builds["new"]["code"]:
        raise ValueError("Expected separate application revisions")
    metadata = dict(indices=indices, builds=builds, inventory=args.inventory_sha256,
                    gene_strategy=spec["gene_strategy"], tools=tools,
                    driver=digest(DRIVER), workflow=digest(Path(__file__)))
    if args.read:
        if metadata != read(dest/"manifest.json"):
            raise ValueError("Changed workflow or builds")
    else:
        pin_cores(4)
        dest.mkdir()
        save(dest/"manifest.json", metadata)
    cases = []
    for i in indices:
        name = labels[i]
        result = run_case(dest/name, rows[name], evidence["cases"][name], spec, builds, i, args.read, tools)
        cases.append(result)
        print(name, {k:v["status"] for k,v in result.get("arms", {}).items()}, flush=True)
    if not args.indices:
        report = summarize(cases, seeds, exact_phy=spec["gene_strategy"] == "auto")
        if args.read:
            if report != read(dest/"summary.json"):
                raise ValueError("Changed paired results")
        else:
            save(dest/"summary.json", report)
        print(json.dumps(report, allow_nan=False))


if __name__ == "__main__":
    main()
