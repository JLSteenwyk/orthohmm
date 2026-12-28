"""R970. Keep the original alignment and present its rows in another order."""
import json
from pathlib import Path
from threading import Lock
from unittest.mock import patch

import tie_worker


def reorder(data, tokens, expected):
    """Move intact FASTA records, keeping each header attached to its sequence."""
    if not data.startswith(b">") or not data.endswith(b"\n"):
        raise ValueError("Missing record boundary")
    rows = {}
    for record in data[1:].split(b"\n>"):
        header, _, residues = record.rstrip(b"\n").partition(b"\n")
        gene = tokens[header.decode("ascii")]
        if not residues or gene in rows:
            raise ValueError("Empty or repeated sequence record")
        rows[gene] = b">"+header+b"\n"+residues+b"\n"
    if sorted(rows) != sorted(expected) or sorted(rows) != sorted(tokens.values()):
        raise ValueError("Missing or duplicated leaf")
    out = b"".join(rows[k] for k in expected)
    if len(out) != len(data):
        raise ValueError("Noncanonical FASTA record")
    return out


def run():
    from orthohmm import phylogeny_pipeline as pp
    plan = json.loads(Path("orders.json").read_text())
    wanted = {tuple(sorted(row)): row for row in plan}
    if not wanted or len(wanted) != len(plan):
        raise ValueError("Missing or repeated experiment")
    records, changed, lock = {}, {}, Lock()
    folder = Path("presented")
    folder.mkdir()
    write, tree = pp._write_token_fasta, pp._tree_command

    def write_tokens(path, genes, sequences):
        tokens = write(path, genes, sequences)
        if path.parent.name == "candidate_fastas":
            with lock:
                if path.name in records:
                    raise ValueError("Reused family name")
                records[path.name] = tokens.copy()
        return tokens

    def order(executable, path):
        if path.parent.name == "alignments":
            with lock:
                tokens = records[path.name]
                key = tuple(sorted(tokens.values()))
                if key in wanted:
                    destination = folder/path.name
                    with destination.open("xb") as f:
                        f.write(reorder(path.read_bytes(), tokens, wanted[key]))
                    changed[path.name] = wanted[key]
                    path = destination.resolve()
        return tree(executable, path)

    with patch.object(pp, "_write_token_fasta", write_tokens), patch.object(pp, "_tree_command", order):
        tie_worker.run()
    if sorted(changed.values()) != sorted(plan):
        raise ValueError("Incomplete tree order intervention")
    with Path("applied.json").open("x") as f:
        json.dump(changed, f, sort_keys=True)


if __name__ == "__main__":
    run()
