"""Check matched FASTA and OrthoHMM2 products (Python 3.10+, standard library only).

Read-only. Prints a command, never starts the application or overwrites a file.
Use a fresh output directory. See REPRODUCE.md for versions and scoring.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shlex


HERE = Path(__file__).resolve().parent
SIZES = {"ob4":4, "ob8":8, "ob":12, "three":12, "qfo":78, "ygob":16}
MODES = ("seq", "phy")
ARMS = ("control", "recovery")
WORK = Path("orthohmm_working_res")
PHY = Path("orthohmm_phylogeny")
CHECKPOINT = WORK/"high_sensitivity_checkpoint"
SEARCH = ("gene_to_species","hit_queries","hit_targets","hit_scores")
GROUPS = Path("orthohmm_orthogroups.txt")
PAIRS = PHY/"orthohmm_pairwise_orthologs.tsv"
EVENTS = PHY/"orthohmm_reconciliation_nodes.tsv"
TREE = PHY/"species_tree.rooted.nwk"
EVIDENCE = PHY/"orthohmm_recovery.tsv"
EDGES = WORK/"orthohmm_edges.txt"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def stamp(values):
    return hashlib.sha256(json.dumps(values, sort_keys=True).encode()).hexdigest()


def rows(name):
    with (HERE/name).open(newline="", encoding="utf-8") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def inputs(folder, expected):
    files = {f.name:f for f in folder.iterdir()}
    if not expected or files.keys() != expected.keys():
        raise ValueError(f"Input inventory differs: {sorted(files.keys() ^ expected.keys())}")
    for name, wanted in expected.items():
        if not files[name].is_file() or digest(files[name]) != wanted:
            raise ValueError(f"Input content differs: {name}")
    return stamp(expected)


def families(base, relative, *, trees):
    sources = {f.stem for f in (base/relative/"candidate_fastas").glob("*.faa")}
    alignments = {f.stem for f in (base/relative/"alignments").glob("*.faa")}
    if not sources or sources != alignments:
        raise ValueError(f"Incomplete alignment set: {relative}")
    for stem in sorted(sources):
        for folder in ("candidate_fastas","alignments"):
            yield relative/folder/(stem+".faa")
    if trees:
        wanted = {f"{s}.{kind}.nwk" for s in sources for kind in ("raw","rooted","reconciled")}
        if {f.name for f in (base/relative/"gene_trees").glob("*.nwk")} != wanted:
            raise ValueError("Gene family tree inventory differs")
        for path in sorted(wanted):
            yield relative/"gene_trees"/path


def products(out, mode, arm):
    if mode not in MODES or arm not in ARMS:
        raise ValueError("Unknown mode or arm")
    if (out/PHY).exists() != (mode=="phy") or (out/EVIDENCE).exists() != (
            mode=="phy" and arm=="recovery"):
        raise ValueError("Phylogenetic or recovery output disagrees with requested arm")
    files = [GROUPS, EDGES, WORK/"orthohmm_edges_clustered.txt", CHECKPOINT/"gene_names.txt"]
    files.extend(CHECKPOINT/(k+".npy") for k in SEARCH)
    if mode == "phy":
        files.extend(WORK/k for k in ("phylogeny_candidate_merges.json",
                     "phylogeny_candidate_seeds.tsv", "phylogeny_candidate_superfamilies.txt"))
        files.extend([PAIRS, EVENTS, TREE, PHY/"orthohmm_hierarchical_orthogroups.tsv",
                      PHY/"orthohmm_pairwise_orthologs_confidence.tsv", PHY/"orthohmm_root_hogs.tsv"])
        markers = PHY/"species_tree_inference"
        files.extend(families(out, PHY, trees=True))
        files.extend(families(out, markers, trees=False))
        files.extend([markers/"species_tree_alignment.faa", markers/"species_tree.raw.nwk"])
    # Preserve the published file-set definition. Recovery evidence is a
    # separate product, not present in the original panel v1 inventory.
    h = hashlib.sha256()
    keys = {}
    for f in sorted(files, key=lambda p:p.as_posix()):
        key = digest(out/f)
        keys[f] = key
        h.update(json.dumps([f.as_posix(), key], separators=(",",":")).encode()+b"\n")
    search = {k:keys[CHECKPOINT/(k+".npy")] for k in SEARCH}
    search["names"] = keys[CHECKPOINT/"gene_names.txt"]
    return dict(file_count=len(keys), scientific_files=h.hexdigest(),
                search=stamp(search), edges=keys[EDGES], membership=keys[GROUPS],
                pairs=keys.get(PAIRS,"NA"), events=keys.get(EVENTS,"NA"), tree=keys.get(TREE,"NA"),
                evidence=digest(out/EVIDENCE) if (out/EVIDENCE).exists() else "NA")


def validate(out, record):
    got = products(out, record["mode"], record["arm"])
    changed = [k for k,v in got.items() if str(v) != str(record[k])]
    if changed:
        raise ValueError("Scientific files differ: "+", ".join(changed))
    return got


def command(src, dest, cpus, mode, arm):
    if cpus < 1 or mode not in MODES or arm not in ARMS:
        raise ValueError("Invalid run")
    spec = json.loads((HERE/"BEST_CONFIG.json").read_text())
    settings = [*spec["seq"]]
    if mode == "phy":
        settings.extend(spec["phy_add"])
    if arm == "recovery":
        settings.extend(spec["production_candidate"]["add"])
    return ["python", "-m", "orthohmm", str(src), "-o", str(dest/"out"), "-c", str(cpus),
            "--threads_per_worker", "4", *settings, "--metrics_json", str(dest/"metrics.json")]


def reference(ds, mode, arm):
    data = [r for r in rows("R696_inputs.tsv") if r["dataset"] == ds]
    names = {r["filename"]:r["sha256"] for r in data}
    record, = (r for r in rows("R696_products.tsv") if
               (r["dataset"],r["mode"],r["arm"]) == (ds,mode,arm))
    if len(names) != SIZES[ds] or len(data) != len(names) or stamp(names) != record["input_sha"]:
        raise ValueError("Inconsistent reference")
    return names, record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=SIZES)
    parser.add_argument("mode", choices=MODES)
    parser.add_argument("arm", choices=ARMS)
    parser.add_argument("input", type=Path)
    parser.add_argument("directory", type=Path, help="Run directory containing out/ and metrics.json")
    parser.add_argument("--verify", action="store_true", help="Check completed output instead of printing a command")
    args = parser.parse_args()
    names, record = reference(args.dataset, args.mode, args.arm)
    src, target = args.input.resolve(), args.directory.resolve()
    inputs(src,names)
    if args.verify:
        result = validate(target/"out", record)
        print(f"Matched {len(names)} inputs and {result['file_count']} scientific files;"
              f" recovery evidence: {result['evidence']}")
    else:
        if not target.is_dir() or any(target.iterdir()) or target.is_relative_to(src):
            parser.error("Provide an existing empty run directory outside the input folder")
        print("# Reference application: "+record["app"])
        print(shlex.join(command(src,target,int(record["cpus"]),args.mode,args.arm)))


if __name__ == "__main__":
    main()
