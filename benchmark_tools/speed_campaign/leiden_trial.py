"""Fresh single-core clustering processes with identical directed-hit inputs."""
import argparse
import json
from pathlib import Path
import runpy
import subprocess
import sys
import time

from profile_cli import digest, pin_cores


def peak_kib():
    # ru_maxrss can retain a pre-exec peak from graph construction.
    for line in Path("/proc/self/status").read_text().splitlines():
        if line.startswith("VmHWM:"):
            _, value, unit = line.split()
            if unit == "kB" and int(value) > 0:
                return int(value)
    raise RuntimeError("Missing Linux process high-water mark")


def trial(module, graph, output):
    import numpy as np
    from orthohmm.helpers import IndexedEdges

    work = output/"orthohmm_working_res"
    work.mkdir(parents=True)
    names = (graph/"gene_names.txt").read_text().splitlines()
    data = [np.load(graph/(k+".npy"), allow_pickle=False)
            for k in ("sources", "targets", "weights")]
    edges = IndexedEdges(names, *data)
    cluster = runpy.run_path(str(module))["_execute_leiden_in_process"]
    wall, cpu = time.perf_counter(), time.process_time()
    cluster(0.1, str(output), edges=edges, include_isolates=True, seed=4)
    record = dict(cpu=time.process_time()-cpu, wall=time.perf_counter()-wall,
                  process_peak_kib=peak_kib(),
                  source=digest(module), edges=len(edges), genes=len(names),
                  clusters=digest(work/"orthohmm_edges_clustered.txt"))
    (output/"result.json").write_text(json.dumps(record)+"\n")


def main():
    import numpy as np
    from orthohmm import accuracy
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("profile", "reference", "candidate", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    pin_cores(1)
    checkpoint = args.profile/"out/orthohmm_working_res/high_sensitivity_checkpoint"
    names, species, *hits = accuracy.load_accuracy_checkpoint(checkpoint)
    edges = accuracy.build_rbnh_edges(names, species, *hits)
    args.out.mkdir()
    (args.out/"gene_names.txt").write_text("".join(g+"\n" for g in names))
    for key in ("sources", "targets", "weights"):
        np.save(args.out/(key+".npy"), getattr(edges, key), allow_pickle=False)
    expected = None
    for i, module in enumerate((args.reference, args.candidate, args.candidate, args.reference)):
        output = args.out/str(i)
        subprocess.run([sys.executable, __file__, "--trial", str(module), str(args.out),
                        str(output)], check=True)
        row = json.loads((output/"result.json").read_text())
        if expected is None:
            expected = row["clusters"]
        if row["clusters"] != expected or row["source"] != digest(module):
            raise ValueError("Partition or code changed")
        print(i, json.dumps(row), flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--trial"]:
        trial(*map(Path, sys.argv[2:]))
    else:
        main()
