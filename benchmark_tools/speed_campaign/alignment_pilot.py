"""Screen aligners on archived families; this is not an accuracy benchmark."""
import argparse
import itertools
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
from time import perf_counter

from profile_cli import digest, inputs, pin_cores
from schedule_replay import lengths
from orthohmm import phylogeny_pipeline as phy


def sample(directory, n):
    paths = sorted(directory.glob("Family*.faa"), key=lambda p: (p.stat().st_size, p.name))
    if n < 6 or n % 6 or n > len(paths):
        raise ValueError("Need a multiple of six no larger than the number of families")
    return [paths[(2*i+1)*len(paths)//(2*n)] for i in range(n)]


def longest_members(directory, count):
    files = list(directory.glob("Family*.faa"))
    if count < 2 or count % 2 or count > len(files):
        raise ValueError("Expected an even number of families in range")
    return sorted(files, key=lambda path: (-lengths(path)[1], path.name))[:count]


def command(method, tools, path):
    if method == "mafft":
        return phy._aligner_command(tools["mafft"], path)
    if method == "kalign":
        return [tools["kalign"], "-i", str(path), "--type", "protein", "--nthreads", "1",
                "--format", "fasta", "--quiet"]
    if method == "clustalo":
        return [tools["clustalo"], "-i", str(path), "--seqtype=Protein",
                "--threads=1", "--outfmt=fasta"]
    if method == "fast_mafft":
        return [tools["mafft"], "--thread", "1", "--retree", "1",
                "--maxiterate", "0", "--anysymbol", str(path)]
    if method in ("local_two", "retree_two"):
        distance = ["--localpair"] if method == "local_two" else ["--retree", "2"]
        return [tools["mafft"], "--thread", "1", *distance,
                "--maxiterate", "2", "--anysymbol", str(path)]
    if method == "famsa":
        return [tools["famsa"], "-t", "1", str(path), "STDOUT"]
    if method == "unrefined":
        return [tools["famsa"], "-t", "1", "-refine_mode", "off", str(path), "STDOUT"]
    raise ValueError(method)


def cpu():
    stats = resource.getrusage(resource.RUSAGE_CHILDREN)
    return stats.ru_utime + stats.ru_stime


def run(cmd, output):
    before = cpu()
    start = perf_counter()
    with output.open("xb") as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.PIPE, check=True, timeout=900)
    return dict(wall=perf_counter()-start, cpu=cpu()-before)


def validate(original, aligned):
    rows = phy._read_fasta(aligned)
    with aligned.open() as file:
        count = sum(line.startswith(">") for line in file)
    if count != len(original) or set(original) != set(rows):
        raise ValueError("identifier mismatch")
    widths = {len(s) for s in rows.values()}
    if len(widths) != 1 or 0 in widths:
        raise ValueError("nonrectangular or empty alignment")
    for token, s in rows.items():
        if s.replace("-", "").upper() != original[token].replace("-", "").upper():
            raise ValueError(f"residues changed in {token}")
    return widths.pop()


def slow_families(trace, count):
    events = {}
    for file in trace.glob("*.jsonl"):
        for line in file.read_text().splitlines():
            record = json.loads(line)
            if record["stage"] != "alignment":
                continue
            key = record["family"]
            if key in events:
                raise ValueError("Multiple alignments per family")
            events[key] = record["seconds"]
    if count < 2 or count % 2 or count > len(events):
        raise ValueError("Expected an even number of families in range")
    return sorted(events, key=lambda k: (-events[k], k))[:count], events


def challenger_orders(paths, tools):
    from alignment_screen import alternative_command
    orders = list(itertools.permutations(("fast_mafft", "retree_two", "kalign")))
    if not paths or len(paths) % len(orders):
        raise ValueError("Need complete sets of six for balanced orders")
    for path in paths:
        selected, _, _ = alternative_command(path, "kalign", tools)
        if selected != command("kalign", tools, path):
            raise ValueError("Kalign fallback family in requested comparison")
    return [("mafft", *order) for order in orders]


def analyze(path, out, methods, tools, species_tree, species, archived_wall=None):
    family = path.stem
    genes = json.loads((path.parents[1]/"checkpoints"/(family+".json")).read_text())["genes"]
    tokens = phy._gene_tokens(genes)
    raw = phy._read_fasta(path)
    if set(raw) != set(tokens):
        raise ValueError("source mismatch")
    gene_species = {g: species[g] for g in genes}
    row = dict(family=family, digest=digest(path), genes=len(raw),
               residues=sum(map(len, raw.values())), order=methods, runs={})
    groups, pairs = {}, {}
    for method in methods:
        result = row["runs"][method] = {}
        alignment = out / f"{family}.{method}.faa"
        tree = alignment.with_suffix(".nwk")
        try:
            if method == "mafft" and archived_wall is not None:
                alignment = path.parents[1]/"alignments"/path.name
                tree = path.parents[1]/"gene_trees"/(family+".raw.nwk")
                result["archived_alignment_wall"] = archived_wall
                checkpoint = path.parents[1]/"checkpoints"/(family+".json")
                if digest(tree) != json.loads(checkpoint.read_text())["raw_tree_sha256"]:
                    raise ValueError("Changed reference tree")
                result["width"] = validate(raw, alignment)
            else:
                result["alignment"] = run(command(method, tools, path), alignment)
                result["width"] = validate(raw, alignment)
                result["fasttree"] = run(phy._tree_command(tools["FastTree"], alignment), tree)
            rooted = phy._root_external_gene_tree(tree.read_text(), tokens, species_tree, gene_species)
            reconciled = phy.reconcile_gene_tree(
                rooted, species_tree, gene_species, family_id=family,
                root_duplication_rule="species_overlap", pair_orthology_rule="positive_paralogy")
            groups[method] = {frozenset(x) for x in reconciled.root_groups}
            pairs[method] = {tuple(sorted(x)) for x in reconciled.ortholog_pairs}
            result["pairs"] = len(pairs[method])
        except (subprocess.SubprocessError, ValueError, RuntimeError) as exc:
            result["error"] = str(exc)[:250]
    if "mafft" in pairs:
        for method in pairs:
            row["runs"][method].update(
                lost=len(pairs["mafft"]-pairs[method]), added=len(pairs[method]-pairs["mafft"]),
                same_groups=groups[method] == groups["mafft"])
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--famsa", type=Path)
    p.add_argument("--families", type=int, default=48)
    options = p.add_mutually_exclusive_group()
    options.add_argument("--slow-profile", type=Path, help="Completed reference with alignment traces")
    p.add_argument("--slow-kalign", type=Path, help="Screen three challengers on --slow-profile")
    options.add_argument("--refinement", action="store_true", help="Include unrefined FAMSA instead of fast MAFFT")
    options.add_argument("--longest", action="store_true", help="MAFFT vs unrefined FAMSA on longest members")
    options.add_argument("--mafft-only", action="store_true", help="Compare two bounded refinements with auto")
    options.add_argument("--alternatives", type=Path, nargs=2, metavar=("KALIGN", "CLUSTALO"),
                         help="Compare two alternate protein aligners with MAFFT")
    args = p.parse_args()
    if args.slow_kalign and (not args.slow_profile or args.famsa):
        p.error("--slow-kalign requires --slow-profile and replaces --famsa")
    if not (args.mafft_only or args.alternatives or args.famsa or args.slow_kalign):
        p.error("Provide --famsa, --mafft-only, --alternatives or --slow-kalign")
    cpus = pin_cores(1)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[var] = "1"
    args.out.mkdir()
    tools = {tool: shutil.which(tool) for tool in ("mafft", "FastTree")}
    if args.slow_kalign:
        tools["kalign"] = str(args.slow_kalign.resolve(strict=True))
    elif args.alternatives:
        for name, path in zip(("kalign", "clustalo"), args.alternatives):
            tools[name] = str(path.resolve(strict=True))
    elif not args.mafft_only:
        tools["famsa"] = str(args.famsa.resolve(strict=True))
    if args.slow_profile:
        folder = args.slow_profile/"out"/"orthohmm_phylogeny"
        files = json.loads((args.slow_profile/"manifest.json").read_text())["inputs"]
        source, expected = inputs(args.archive, len(files))
        if files != expected:
            raise ValueError("Wrong reference proteomes")
    else:
        source, expected = inputs(args.archive, 12)
        folder = (args.archive / "benchmarks/results/threadripper_scaling_v1/run_24"
                  / "orthohmm_satellite_v2/orthohmm_phylogeny")
    ref_tree = folder/"species_tree.rooted.nwk"
    tree = phy.parse_species_tree(ref_tree, list(expected)).tree
    species = {}
    for filename in expected:
        with (source / filename).open() as handle:
            for line in handle:
                if line.startswith(">"):
                    gene = line[1:].split()[0]
                    if gene in species:
                        raise ValueError(f"ambiguous gene: {gene}")
                    species[gene] = phy.canonical_species_name(filename)
    archived = {}
    if args.slow_profile:
        names, archived = slow_families(args.slow_profile/"trace", args.families)
        summary = json.loads((folder/"reconciliation_summary.json").read_text())
        if summary["reconciled_families"] != len(archived):
            raise ValueError("Incomplete alignment trace")
        selected = [folder/"candidate_fastas"/(name+".faa") for name in names]
        orders = (challenger_orders(selected, tools) if args.slow_kalign else
                  [("mafft", "famsa", "fast_mafft"), ("mafft", "fast_mafft", "famsa")])
    elif args.longest:
        selected = longest_members(folder/"candidate_fastas", args.families)
        orders = [("mafft", "unrefined"), ("unrefined", "mafft")]
    elif args.mafft_only:
        selected = sample(folder/"candidate_fastas", args.families)
        orders = list(itertools.permutations(("mafft", "local_two", "retree_two")))
    elif args.alternatives:
        selected = sample(folder/"candidate_fastas", args.families)
        orders = list(itertools.permutations(("mafft", "kalign", "clustalo")))
    else:
        selected = sample(folder/"candidate_fastas", args.families)
        alternative = "unrefined" if args.refinement else "fast_mafft"
        orders = list(itertools.permutations(("mafft", alternative, "famsa")))
    settings = dict(cpus=cpus, tree=digest(ref_tree), files=expected,
                    programs={k: [v, digest(Path(v))] for k, v in tools.items()},
                    selected=[path.name for path in selected], pipeline=digest(Path(phy.__file__)))
    (args.out/"settings.json").write_text(json.dumps(settings, indent=2))
    with (args.out/"pilot.jsonl").open("x") as stream:
        for i, path in enumerate(selected):
            row = analyze(path, args.out, orders[i % len(orders)], tools, tree, species,
                          archived.get(path.stem))
            print(json.dumps(row), file=stream, flush=True)
            print(path.name, [r.get("error") for r in row["runs"].values() if "error" in r],
                  flush=True)


if __name__ == "__main__":
    main()
