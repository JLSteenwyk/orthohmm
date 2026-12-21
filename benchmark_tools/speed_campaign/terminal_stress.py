"""Terminal indel perturbations for a supplementary sensitivity screen."""
import hashlib
import random
from pathlib import Path

from Bio import SeqIO

from profile_cli import digest

PROTOCOL = "terminal_3pct_v1"


def perturb(sequence, seed, gene):
    if not sequence:
        raise ValueError("Empty sequence")
    key = f"{PROTOCOL}:{seed}:{gene}".encode("utf8")
    rng = random.Random(int.from_bytes(hashlib.sha256(key).digest(), "big"))
    size = max(1, (3*len(sequence)+50)//100)
    if rng.getrandbits(1) and len(sequence) > 1:
        at = rng.randrange(len(sequence)-size+1)
        return sequence[:at]+sequence[at+size:]
    at = rng.randrange(len(sequence)+1)
    return sequence[:at]+"".join(rng.choices(sequence, k=size))+sequence[at:]


def transformed(prepared, seed, dest, verify=False):
    name, truth, records, owners, species = prepared
    if not verify:
        dest.mkdir(parents=True)
    result = []
    for item in records:
        source = Path(item["absolute_path"])
        path = dest/source.name
        with source.open() as stream:
            data = "".join(f">{row.id}\n{perturb(str(row.seq), seed, row.id)}\n"
                           for row in SeqIO.parse(stream, "fasta")).encode("ascii")
        if verify:
            if path.read_bytes() != data:
                raise ValueError("Terminal perturbation does not reproduce")
        else:
            with path.open("xb") as out:
                out.write(data)
        result.append(dict(absolute_path=str(path), path=item["path"],
                           sha256=digest(path), bytes=len(data)))
    return name, truth, result, owners, species
