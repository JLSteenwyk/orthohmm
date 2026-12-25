"""Build the compact diagnostic record from verified Slurm products."""
import csv
import re

from common import HERE, REC, digest, read
from report import table


def collect(limit=7):
    datasets = ["ob", "three", "qfo"]
    out, inventory = {}, []
    for i in range(1, limit+1):
        for dataset in datasets:
            folder = REC / f"results/R{i:03}-{dataset}"
            path = folder / ("replay.json" if i == 1 else "verified.json")
            data = read(path)
            log, = (REC / "logs").glob(f"*-{data['job']}.log")
            costs = log.read_text()
            if "Exit status: 0\n" not in costs:
                raise ValueError("Unsuccessful job")
            resource = lambda s: re.search(s, costs).group(1)
            duration = resource(r"Elapsed .*?: ([0-9.:]+)")
            wall = sum(float(t)*60**k for k, t in enumerate(reversed(duration.split(":"))))
            cpu = sum(float(resource(key + r" time \(seconds\): ([0-9.]+)")) for key in ("User", "System"))
            inventory.append(dict(experiment=f"R{i:03}", dataset=dataset, job=data["job"],
                wall_s=wall, cpu_s=round(cpu, 4), max_process_kib=resource(r"resident set size \(kbytes\): (\d+)"),
                receipt=path.name, sha256=digest(path)))
            if i < 5:
                continue
            for file, sha in data["files"].items():
                f = folder / file
                if digest(f) != sha:
                    raise ValueError("Changed evidence")
                if f.suffix == ".tsv":
                    with f.open() as stream:
                        for row in csv.DictReader(stream, delimiter="\t"):
                            out.setdefault(file, []).append(dict(dataset=dataset, **row))
    for name, rows in out.items():
        table(HERE / ("TRACE_"+name), rows)
    table(HERE / "TRACE_inventory.tsv", inventory)


if __name__ == "__main__":
    collect()
