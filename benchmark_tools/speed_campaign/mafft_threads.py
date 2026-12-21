"""Test MAFFT pairwise-only parallelism on slow families and size controls."""
import argparse
import json
from pathlib import Path
import resource
import shutil
import subprocess
import time

from alignment_pilot import command, cpu, digest, phy, pin_cores, sample, slow_families, validate


def argv(mafft, path, threads):
    baseline = command("mafft", {"mafft": mafft}, path)
    if baseline[1:3] != ["--thread", "1"] or threads not in (1, 4):
        raise ValueError("Unexpected thread configuration")
    if threads == 1:
        return baseline
    return [mafft, "--thread", "4", "--threadtb", "1", "--threadit", "1", *baseline[3:]]


def run(mafft, path, dest, threads):
    args = argv(mafft, path, threads)
    with dest.open("xb") as handle:
        before = cpu()
        start = time.monotonic()
        subprocess.run(args, check=True, stdout=handle, stderr=subprocess.PIPE)
        elapsed = time.monotonic() - start
        used = cpu() - before
    # ru_maxrss is a running maximum over all completed children.
    return dict(command=args, wall=elapsed, cpu=used,
                max_child_kib_so_far=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                width=validate(phy._read_fasta(path), dest), sha256=digest(dest))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("profile", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    cpus = pin_cores(4)
    mafft = shutil.which("mafft")
    root = args.profile/"out/orthohmm_phylogeny"
    inputs = root/"candidate_fastas"
    slow, _ = slow_families(args.profile/"trace", 6)
    controls = [f.stem for f in sample(inputs, 12)]
    if set(slow) & set(controls):
        raise ValueError("Overlapping strata")
    args.out.mkdir()
    plan = dict(cores=cpus, mafft=mafft, sha256=digest(Path(mafft)), slow=slow, controls=controls)
    (args.out/"plan.json").write_text(json.dumps(plan, indent=2))
    with (args.out/"trial.jsonl").open("x") as f:
        for i, family in enumerate(controls + slow[::-1]):
            path = inputs/(family+".faa")
            old = root/"alignments"/path.name
            validate(phy._read_fasta(path), old)
            expected = digest(old)
            order = (1, 4) if i % 2 == 0 else (4, 1)
            results = {}
            for threads in order:
                dest = args.out/f"{family}.{threads}.faa"
                data = run(mafft, path, dest, threads)
                results[threads] = data
                print(json.dumps(dict(family=family, slow=family in slow, threads=threads,
                                      input_sha256=digest(path), expected=expected, **data)),
                      file=f, flush=True)
                if data["sha256"] != expected:
                    raise ValueError(f"Changed alignment: {family} at {threads} threads")
            print(family, results[4]["wall"]/results[1]["wall"], flush=True)


if __name__ == "__main__":
    main()
