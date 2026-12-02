"""Align long Hieranoid groups without altering their IDs or residues."""

from io import StringIO
import os
from pathlib import Path
import subprocess
import sys

from Bio import SeqIO


def align(source, destination, mafft):
    before = list(SeqIO.parse(source, "fasta"))
    command = [mafft, "--quiet", "--amino", "--retree", "1", "--maxiterate", "0",
               "--memsave", "--thread", "1", str(source)]
    result = subprocess.run(command, text=True, stdout=subprocess.PIPE, check=True)
    after = list(SeqIO.parse(StringIO(result.stdout), "fasta"))
    expected = {r.id: str(r.seq).upper() for r in before}
    restored = {r.id: str(r.seq).replace("-", "").upper() for r in after}
    if (len(before) < 2 or len(expected) != len(before) or len(after) != len(before)
            or len({len(r.seq) for r in after}) != 1 or restored != expected):
        raise ValueError("Long-group alignment changed a sequence or identifier")
    print(f"Long-group MAFFT: {len(after)} sequences, {len(after[0].seq)} columns", file=sys.stderr)
    for r in after:
        r.seq = r.seq.upper()
    SeqIO.write(after, destination, "fasta")


if __name__ == "__main__":
    align(Path(sys.argv[1]), Path(sys.argv[2]), os.environ["HIERANOID_MAFFT"])
