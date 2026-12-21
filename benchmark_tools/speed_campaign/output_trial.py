"""Paired one-core writer benchmark using real post-reconciliation pairs."""
import argparse
import csv
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

from orthohmm import phylogeny_pipeline as phy
from profile_cli import digest, pin_cores


NAMES = ("orthohmm_pairwise_orthologs.tsv", "orthohmm_pairwise_orthologs_confidence.tsv")
EXPECTED = ("fea0937eeea83705390d981e0f523494ea178db486e17b8168a308d8ad5bd51a",
            "bbced7f7d610cbb8df7a6486f7b05231681f2211d9ac88473a4068ff268cbb07")


def one(source, output):
    owners = {}
    count = 0
    calls = {}
    def intern(gene, species):
        if owners.setdefault(gene, sys.intern(species)) != species:
            raise ValueError("Gene changed species")
        return sys.intern(gene)
    with (source/NAMES[1]).open() as stream:
        reader = csv.reader(stream, delimiter="\t")
        next(reader)
        for a, sa, b, sb, value in reader:
            a, b = intern(a, sa), intern(b, sb)
            count += 1
            calls.setdefault(a, []).append((a,b,sys.intern(value)))
    if count != 955800:
        raise ValueError("Unexpected pair count")
    # Bound per-outcome tuple sizes. No node annotation or group rendering.
    outcomes = [phy.FamilyOutcome(a,(),(),tuple((x,y) for x,y,_ in rows),tuple(rows),None,False)
                for a,rows in calls.items()]
    del calls
    output.mkdir()
    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    wall, cpu = time.monotonic(), time.process_time()
    result = phy._write_stage_outputs(outcomes, output/"clusters", output, owners, {})
    elapsed, used = time.monotonic()-wall, time.process_time()-cpu
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if result.ortholog_pairs != 955800 or tuple(digest(output/p) for p in NAMES) != EXPECTED:
        raise ValueError("Output mismatch")
    print(json.dumps(dict(wall=elapsed, cpu=used, peak_kib=peak, before_kib=before,
                          source=digest(Path(phy.__file__)))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "reference", "candidate", "out"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--worker", action="store_true")
    args = parser.parse_args()
    cpus = pin_cores(1)
    if args.worker:
        one(args.source, args.out)
        return
    if tuple(digest(args.source/p) for p in NAMES) != EXPECTED:
        raise ValueError("Unexpected source pairs")
    args.out.mkdir()
    with (args.out/"trial.jsonl").open("x") as log:
        for i in range(3):
            for arm in ("reference","candidate")[::(-1)**i]:
                work = args.out/f"{arm}-{i}"
                env = dict(os.environ, PYTHONPATH=str(getattr(args,arm).resolve()))
                cmd = [sys.executable, __file__, args.source, args.reference, args.candidate, work, "--worker"]
                data = json.loads(subprocess.check_output(cmd, env=env, text=True))
                data.update(arm=arm, replicate=i, cpus=cpus)
                print(json.dumps(data), file=log, flush=True)
                print(arm, i, data["wall"], data["peak_kib"], flush=True)


if __name__ == "__main__":
    main()
