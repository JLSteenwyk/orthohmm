"""Diagnostic list scheduling using fresh family's FASTA -> checkpoint mtimes."""
import argparse
from dataclasses import dataclass
import heapq
import json
from pathlib import Path


@dataclass(frozen=True)
class Task:
    name: str
    residues: int
    seconds: float
    start: float
    longest: int = 0


def lengths(path):
    sizes = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            sizes.append(0)
        elif line:
            sizes[-1] += len(line)
    if not sizes or min(sizes) <= 0:
        raise ValueError(f"Missing sequence: {path}")
    return sum(sizes), max(sizes)


def tasks(folder):
    summary = json.loads((folder / "reconciliation_summary.json").read_text())
    if summary["checkpoint_hits"] or summary["remapped_checkpoint_hits"]:
        raise ValueError("Cannot replay reused checkpoints")
    paths = sorted((folder / "candidate_fastas").glob("Family*.faa"))
    if len(paths) != summary["reconciled_families"]:
        raise ValueError("Incomplete or stale run")
    items = []
    for path in paths:
        checkpoint = folder / "checkpoints" / (path.stem + ".json")
        start = path.stat().st_mtime
        duration = checkpoint.stat().st_mtime - start
        if duration <= 0:
            raise ValueError(f"Invalid timestamps for {path}")
        residues, longest = lengths(path)
        items.append(Task(path.stem, residues, duration, start, longest))
    return items


def simulate(items, workers):
    if workers < 1:
        raise ValueError("Invalid worker count")
    busy = []
    now = load = peak = 0
    for item in items:
        if len(busy) == workers:
            now = busy[0][0]
            while busy and busy[0][0] <= now:
                load -= heapq.heappop(busy)[1]
        heapq.heappush(busy, (now+item.seconds, item.residues))
        load += item.residues
        peak = max(peak, load)
    return dict(wall=max(t for t, _ in busy), concurrent_residues=peak)


def schedules(items):
    yield "original", items
    yield "descending", sorted(items, key=lambda t: -t.residues)
    # Keep most jobs in input order; only promote extreme protein lengths.
    by_length = sorted(items, key=lambda t: -t.longest)
    for count in (1, 4):
        promoted = set(by_length[:count])
        yield f"longest{count}", by_length[:count] + [t for t in items if t not in promoted]
    # Spread large families across worker starts; do not change the worker budget.
    for stride in (4, 8, 16):
        largest = sorted(items, key=lambda t: -t.residues)[:(len(items)+stride-1)//stride]
        selected = set(largest)
        others = iter(t for t in items if t not in selected)
        yield f"interleave{stride}", [largest[i//stride] if i % stride == 0 else next(others)
                                       for i in range(len(items))]
    yield "oracle", sorted(items, key=lambda t: -t.seconds)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=32)
    args = parser.parse_args()
    items = tasks(args.directory)
    actual = max(t.start+t.seconds for t in items)-min(t.start for t in items)
    result = {k: simulate(order, args.workers) for k, order in schedules(items)}
    print(json.dumps(dict(families=len(items), observed=actual, modeled=result), indent=2))


if __name__ == "__main__":
    main()
