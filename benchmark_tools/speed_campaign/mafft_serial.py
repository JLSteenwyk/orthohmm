"""Compare single-core MAFFT execution paths, retaining mismatches."""
import argparse
import json
from pathlib import Path
import shutil

from alignment_pilot import command, digest, phy, pin_cores, run, sample, validate


def options(exe, path):
    ref = command("mafft", {"mafft": exe}, path)
    if ref[1:3] != ["--thread", "1"]:
        raise ValueError("Unrecognized production command")
    return dict(reference=ref, serial=[exe, "--thread", "0", *ref[3:]],
                quiet=[exe, "--quiet", *ref[1:]],
                serial_progressive=[exe, "--thread", "0", "--threadit", "1", *ref[3:]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phy", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--count", type=int, default=24)
    args = parser.parse_args()
    cpu, = pin_cores(1)
    mafft = shutil.which("mafft")
    if args.count % 4:
        raise ValueError("Need complete four-family blocks")
    args.dest.mkdir()
    files = sample(args.phy/"candidate_fastas", args.count)
    (args.dest/"manifest.json").write_text(json.dumps(dict(
        cpu=cpu, mafft=mafft, sha256=digest(Path(mafft)),
        inputs={str(path): digest(path) for path in files}), indent=2))
    with (args.dest/"trials.jsonl").open("x") as stream:
        for i, path in enumerate(files):
            raw = phy._read_fasta(path)
            commands = options(mafft, path)
            expected = digest(args.phy/"alignments"/path.name)
            for j in (0, 1, 3, 2):
                key = list(commands)[(i + j) % 4]
                out = args.dest/f"{path.stem}.{key}.faa"
                times = run(commands[key], out)
                width = validate(raw, out)
                sha = digest(out)
                print(json.dumps(dict(family=path.stem, arm=key, command=commands[key],
                                      expected=expected, sha256=sha, width=width, **times)),
                      file=stream, flush=True)
                if key == "reference" and sha != expected:
                    raise ValueError(f"Unstable reference: {path}")
            print(i, path.stem, flush=True)


if __name__ == "__main__":
    main()
