"""Compare complete FASTA stores from the current and frozen application."""
import argparse
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import resource
import sys
from time import perf_counter, process_time

import numpy as np

from profile_cli import inputs, pin_cores, digest


def load_sequences(source, name):
    # The sole dependency (matrix definitions) must match in both trees.
    spec = spec_from_file_location("orthohmm.search." + name, source / "sequences.py")
    mod = module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod.SpeciesSequences


def read(store, path):
    wall, cpu = perf_counter(), process_time()
    result = store.from_fasta(str(path), path.name)
    return result, dict(cpu_s=process_time()-cpu, wall_s=perf_counter()-wall)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    pin_cores(1)
    sources = [p.resolve() / "orthohmm/search" for p in (args.reference, args.candidate)]
    if len({digest(p / "matrices.py") for p in sources}) != 1:
        raise ValueError("Matrix definitions differ")
    sys.path.insert(0, str(args.reference.resolve()))
    stores = [load_sequences(src, f"encoder_{i}") for i, src in enumerate(sources)]
    records = []
    for size in (3, 12):
        source, files = inputs(args.archive, size)
        for index, name in enumerate(sorted(files)):
            order = [index % 2, 1 - index % 2]
            first, second = order
            a, t0 = read(stores[first], source / name)
            b, t1 = read(stores[second], source / name)
            if a.ids != b.ids or a.species_file != b.species_file:
                raise ValueError(f"ID mismatch: {name}")
            for key in ("flat_sequences", "offsets", "lengths"):
                x, y = getattr(a, key), getattr(b, key)
                if x.dtype != y.dtype or not np.array_equal(x, y):
                    raise ValueError(f"{name} differs in {key}")
            records.append(dict(name=name, sha256=files[name], genes=len(a.ids),
                                residues=len(a.flat_sequences), order=order,
                                reference=[t0, t1][first], candidate=[t0, t1][second]))
            del a, b
    print(json.dumps(dict(records=records, peak_combined_kib=resource.getrusage(
        resource.RUSAGE_SELF).ru_maxrss, sources=[digest(p / "sequences.py")
                                                for p in sources]), indent=2))


if __name__ == "__main__":
    main()
