"""Paired development screen for dropping MAFFT iterations on similar proteins."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import shutil
from time import perf_counter

from alignment_pilot import command, run, validate
from evaluate_replay import gene_species
from profile_cli import digest, inputs, pin_cores
from schedule_replay import measured, tasks
from tree_pilot import summarize_calls
from orthohmm import phylogeny_pipeline as phy


def route(sequences):
    if not 3 <= len(sequences) <= 32:
        return "size"
    lengths = list(map(len, sequences))
    if min(lengths) < 50 or 10 * min(lengths) < 9 * max(lengths):
        return "length"
    words = []
    for sequence in sequences:
        seq = sequence.upper()
        if not set(seq).issubset("ACDEFGHIKLMNPQRSTVWY"):
            return "alphabet"
        kmers = {seq[i:i+3] for i in range(len(seq)-2)}
        if 2*len(kmers) < len(seq)-2:
            return "complexity"
        words.append(kmers)
    if any(8*len(a & b) < len(a)+len(b) for a, b in combinations(words, 2)):
        return "similarity"
    return "progressive"


def select(items):
    ordered = sorted(items, key=lambda t: (t.residues, t.name))
    n = min(len(ordered), 48)
    return [ordered[(2*i+1)*len(ordered)//(2*n)] for i in range(n)]


def calls(path, dest, order, tools, tree, tree_hash, species):
    name, folder = path.stem, path.parents[1]
    receipt = json.loads((folder/"checkpoints"/(name+".json")).read_text())
    genes = receipt["genes"]
    tokens = phy._gene_tokens(genes)
    raw = phy._read_fasta(path)
    if (receipt["family_id"] != name or receipt["status"] != "complete"
            or receipt["species_tree_sha256"] != tree_hash or set(raw) != set(tokens)
            or len(genes) != len(raw) or route(raw.values()) != "progressive"):
        raise ValueError(f"Wrong screened input: {name}")
    owners = {g: species[g] for g in genes}
    row = dict(name=name, source=digest(path), order=order, runs={})
    results = {}
    for method in order:
        aln = dest/f"{name}.{method}.faa"
        newick = aln.with_suffix(".nwk")
        cmd = command("retree_two", tools, path)
        if method == "progressive":
            cmd[cmd.index("--maxiterate")+1] = "0"
        timer = run(cmd, aln)
        width = validate(raw, aln)
        tree_cmd = phy._tree_command(tools["FastTree"], aln)
        tree_timer = run(tree_cmd, newick)
        if method == "control" and (digest(aln) != digest(folder/"alignments"/path.name)
                                    or digest(newick) != receipt["raw_tree_sha256"]):
            raise ValueError(f"Fresh retree2 control differed: {name}")
        rooted = phy._root_external_gene_tree(newick.read_text(), tokens, tree, owners)
        results[method] = phy.reconcile_gene_tree(
            rooted, tree, owners, family_id=name, root_duplication_rule="species_overlap",
            pair_orthology_rule="positive_paralogy")
        row["runs"][method] = dict(alignment=timer, tree=tree_timer, width=width,
                                   commands=[cmd, tree_cmd], msa=digest(aln), raw=digest(newick))
    if digest(path) != row["source"]:
        raise ValueError("Changed input")
    return dict(**row, **summarize_calls(results["control"], results["progressive"]))


def summarize(meta, rows):
    if ([r["name"] for r in rows] != meta["selected"]
            or any(r["order"] != (["control", "progressive"] if i%2 == 0
                                   else ["progressive", "control"]) for i, r in enumerate(rows))):
        raise ValueError("Incomplete or unbalanced comparison")
    totals = {m: {k: sum(row["runs"][m][part][k] for row in rows for part in ("alignment", "tree"))
                  for k in ("wall", "cpu")} for m in ("control", "progressive")}
    base, alt = totals["control"], totals["progressive"]
    savings = 1-alt["wall"]/base["wall"] if rows else 0
    projected = (meta["eligible_s"]*savings - meta["selection_s"])/meta["external_s"]
    return dict(totals=totals, projected_savings=projected, pairs_lost=sum(r["lost"] for r in rows),
                pairs_added=sum(r["added"] for r in rows), changed_groups=sum(not r["same_groups"] for r in rows),
                changed_alignments=sum(r["runs"]["control"]["msa"] != r["runs"]["progressive"]["msa"]
                                       for r in rows),
                qualifies=projected > (0.02 if meta["size"] == 12 else 0) and alt["cpu"] < base["cpu"])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "profile", "dest"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    cpus = pin_cores(1)
    root, dest = args.profile.resolve(), args.dest.resolve()
    manifest = json.loads((root/"manifest.json").read_text())
    size = len(manifest["inputs"])
    source, hashes = inputs(args.archive.resolve(), size)
    tools = {k: shutil.which(k) for k in ("mafft", "FastTree")}
    if (size not in (4, 12) or hashes != manifest["inputs"] or manifest["trial"]["name"] != "protected"
            or {v: digest(Path(v)) for v in tools.values()} != manifest["trial"]["tools"]
            or any(digest(source/k) != v for k,v in hashes.items())):
        raise ValueError("Wrong protected reference, inputs or tools")
    folder = root/"out/orthohmm_phylogeny"
    tree_path = folder/"species_tree.rooted.nwk"
    tree = phy.parse_species_tree(tree_path, list(hashes)).tree
    species = gene_species(source, hashes)
    items = measured(root, tasks(folder))
    families = folder/"candidate_fastas"
    start = perf_counter()
    routes = {}
    for t in items:
        seqs = phy._read_fasta(families/(t.name+".faa"))
        reason = route(seqs.values())
        routes.setdefault(reason, []).append(t)
    selection = perf_counter()-start
    eligible = routes.get("progressive", [])
    selected = select(eligible)
    meta = dict(size=size, cpus=cpus, profile=digest(root/"manifest.json"), policy=digest(Path(__file__)),
                inputs=hashes, tools=manifest["trial"]["tools"], tree=digest(tree_path),
                counts={k: len(v) for k,v in routes.items()}, selected=[t.name for t in selected],
                selection_s=selection, external_s=sum(t.seconds for t in items),
                eligible_s=sum(t.seconds for t in eligible))
    dest.mkdir()
    (dest/"screen.json").write_text(json.dumps(meta, indent=2))
    print(meta["counts"], selection, meta["eligible_s"], meta["external_s"], flush=True)
    rows = []
    with (dest/"pairs.jsonl").open("x") as f:
        for i, task in enumerate(selected):
            order = ["control", "progressive"]
            if i % 2:
                order.reverse()
            row = calls(families/(task.name+".faa"), dest, order, tools, tree, meta["tree"], species)
            print(json.dumps(row), file=f, flush=True)
            rows.append(row)
    report = summarize(meta, rows)
    (dest/"report.json").write_text(json.dumps(report, indent=2))
    print(report)


if __name__ == "__main__":
    main()
