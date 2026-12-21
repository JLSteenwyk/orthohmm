"""Time complete MSA profile builds and compare all returned profile fields."""
import argparse
from dataclasses import fields
import importlib.util
import json
from pathlib import Path
import resource
import sys
from types import ModuleType
from time import perf_counter, process_time
from unittest.mock import patch

import numpy as np

from orthohmm.phylogeny_pipeline import _read_fasta
from orthohmm.search import msa_profile
from orthohmm.search.matrices import get_background_freqs, get_matrix
from profile_cli import digest, pin_cores


def load_reference(path):
    # Import the reference center-star and encoding helpers from the same build.
    package = ModuleType("_reference_search")
    package.__path__ = [str(path.resolve().parent)]
    sys.modules[package.__name__] = package
    spec = importlib.util.spec_from_file_location("_reference_search.msa_profile", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def select(source, count):
    paths = sorted(source.glob("Family*.faa"), key=lambda p: (p.stat().st_size, p.name))
    if not 0 < count <= len(paths):
        raise ValueError("Invalid sample size")
    return [paths[(2*i+1)*len(paths)//(2*count)] for i in range(count)]


def run(module, data, matrix, bg, aligned=None):
    times = {}
    def time_call(name, fn):
        def call(*args, **kwargs):
            t, cpu = perf_counter(), process_time()
            result = fn(*args, **kwargs)
            times[name] = [perf_counter()-t, process_time()-cpu]
            if name == "msa" and aligned is not None:
                aligned.append(result)
            return result
        return call

    with (patch.object(module, "compute_pssm", time_call("pssm", module.compute_pssm)),
          patch.object(module, "encode_alignment", time_call("encode", module.encode_alignment)),
          patch.object(module, "center_star_msa", time_call("msa", module.center_star_msa))):
        result = time_call("build", module.build_msa_profile)(list(data.values()), list(data), matrix, bg)
    if result is None:
        raise ValueError("Missing profile")
    return result, times


def compare(a, b):
    for field in fields(a):
        x, y = getattr(a, field.name), getattr(b, field.name)
        if isinstance(x, np.ndarray):
            if x.dtype != y.dtype:
                raise ValueError("Changed dtype")
            np.testing.assert_array_equal(x, y)
        elif x != y:
            raise ValueError("Changed " + field.name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--reference", type=Path)
    p.add_argument("--count", type=int, default=60)
    p.add_argument("--repeats", type=int, default=1)
    args = p.parse_args()
    cpus = pin_cores(1)
    modules = [msa_profile]
    if args.reference:
        modules.insert(0, load_reference(args.reference))
    matrix, bg = get_matrix("BLOSUM62"), get_background_freqs("BLOSUM62")
    files = select(args.source, args.count)
    records = []
    for i, path in enumerate(files):
        data = _read_fasta(path)
        if not 3 <= len(data) <= 200:
            continue
        times = []
        for r in range(args.repeats):
            order = list(range(len(modules)))
            if (r+i) % 2:
                order.reverse()
            result = {}
            aligned = []
            for arm in order:
                result[arm] = run(modules[arm], data, matrix, bg, aligned)
            if len(modules) == 2:
                if len(aligned) != 2 or aligned[0] != aligned[1]:
                    raise ValueError("Alignment differs")
                compare(result[0][0], result[1][0])
            times.append([result[j][1] for j in range(len(modules))])
        records.append(dict(name=path.stem, genes=len(data), sha256=digest(path),
                            columns=result[0][0].length, paired=times))
    if not records:
        raise ValueError("No informative clusters")
    totals = [{stage: np.sum([r["paired"][k][i][stage] for r in records
                             for k in range(args.repeats)], axis=0).tolist()
              for stage in ("build", "msa", "encode", "pssm")} for i in range(len(modules))]
    report = dict(cpus=cpus, modules=[digest(Path(m.__file__)) for m in modules],
                  records=records, totals=totals, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    with args.output.open("x") as out:
        json.dump(report, out)
    print(len(records), sum(r["columns"] for r in records), totals, report["peak_kib"])


if __name__ == "__main__":
    main()
