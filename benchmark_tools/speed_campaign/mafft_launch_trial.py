"""Measure wrapper cost for this host's MAFFT 7.525. Never used by the CLI."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from time import perf_counter

from alignment_pilot import command, cpu, sample, validate
from profile_cli import digest, pin_cores
from orthohmm import phylogeny_pipeline as phy


def eligible(data):
    # Only the first --auto branch, on our own plain unaligned token FASTAs.
    if not data.startswith(b">"):
        return False
    records = data[1:].split(b"\n>")
    if not 3 <= len(records) < 100:
        return False
    for record in records:
        header, _, lines = record.partition(b"\n")
        seq = lines.replace(b"\n", b"")
        if not re.fullmatch(rb"g[0-9]+", header) or not re.fullmatch(rb"[A-Za-z]{1,2999}", seq):
            return False
    return True


def direct(prefix, data):
    # Observed argv on this installation only; private options are not stable.
    if not eligible(data):
        raise ValueError("Unsupported MAFFT branch or FASTA format")
    with tempfile.TemporaryDirectory() as tmp:
        def run(args, source=None):
            binary, *argv = args.split()
            # MAFFT helpers rewind stdin; a pipe is not interchangeable here.
            with open(source or "/dev/null", "rb") as f:
                r = subprocess.run([prefix / binary, *argv], cwd=tmp, stdin=f,
                                   capture_output=True, timeout=900)
            if r.returncode:
                raise RuntimeError(f"{binary}: {r.stderr[-500:]}")
            return r.stdout

        pre = Path(tmp, "pre")
        pre.touch()
        Path(tmp, "orig").write_bytes(data)
        cleaned = Path(tmp, "infile")
        cleaned.write_bytes(run("replaceu -i orig"))
        run("tbfast _ -u 0.0 -l 2.7 -C 1 -b 62 -g -0.100 -f -2.00 -Q 100.0 "
            "-h 0.1 -L _ -+ 16 -W 0.00001 -V -1.53 -s 0.0 -O -C 1 -b 62 "
            "-f -1.53 -Q 100.0 -h 0 -F -l 2.7 -X 0.1", cleaned)
        run("dvtditr -W 0.00001 -E 0.0 -s 0.0 -C 1 -t 0 -F -l 2.7 -z 50 "
            "-b 62 -f -1.53 -Q 100.0 -h 0 -I 16 -X 0.1 -p BAATARI2 -K 0",
            pre)
        pre.write_bytes(run("restoreu -a pre -i orig"))
        return run("f2cl -n -1 -f -l 60", pre)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--count", type=int, default=24)
    args = p.parse_args()
    pin_cores(1)
    mafft = Path(shutil.which("mafft")).resolve()
    prefix = mafft.parent.parent / "libexec/mafft"
    if subprocess.check_output([prefix / "version"]).strip() != b"7.525":
        raise RuntimeError("This trial requires MAFFT 7.525")
    paths = [path for path in sample(args.folder, args.count) if eligible(path.read_bytes())]
    if not paths:
        raise ValueError("No eligible families")
    args.out.mkdir()
    manifest = {tool.name: digest(tool) for tool in
                [mafft, *(prefix / name for name in
                          ("replaceu", "tbfast", "dvtditr", "restoreu", "f2cl"))]}
    (args.out / "tools.json").write_text(json.dumps(manifest, indent=2))
    with (args.out / "pairs.jsonl").open("x") as f:
        for i, path in enumerate(paths):
            order = ["auto", "direct"][::1 if i % 2 == 0 else -1]
            row = dict(family=path.stem, digest=digest(path), order=order)
            out = {}
            for method in order:
                t, c = perf_counter(), cpu()
                if method == "direct":
                    result = direct(prefix, path.read_bytes())
                else:
                    result = subprocess.run(command("mafft", {"mafft": str(mafft)}, path),
                                            check=True, capture_output=True, timeout=900).stdout
                row[method] = dict(wall=perf_counter()-t, cpu=cpu()-c,
                                   sha256=hashlib.sha256(result).hexdigest())
                out[method] = result
            print(json.dumps(row), file=f, flush=True)
            if out["auto"] != out["direct"]:
                raise ValueError(f"Alignment mismatch: {path.name}")
            aligned = args.out / (path.stem + ".aln")
            aligned.write_bytes(out["auto"])
            validate(phy._read_fasta(path), aligned)


if __name__ == "__main__":
    main()
