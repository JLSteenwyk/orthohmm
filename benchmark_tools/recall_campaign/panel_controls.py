"""R694: pair original and recovery scoring units without reordering families."""
import os
import sys

from matched_calls import OUR, ours
from common import HERE, REC, digest, task_cpus, timed, write
from matched_frontiers import ENDPOINTS
from panel import rows
from reference import Dataset
from report import table


def units(key, ref, values, matched):
    for i, ((tp, fp, fn), weight) in enumerate(zip(values.counts, ref.weights, strict=True)):
        fields = dict(tp=tp, fp=fp, fn=fn, weight=weight)
        if matched is not None:
            prev = matched.pop((ref.name, key, i))
            if any(float(prev[name]) != field for name, field in fields.items()):
                raise ValueError(("Recovery unit differs from R668", ref.name, key, i))
        yield dict(endpoint=ref.name, configuration=key, index=i, **fields)


def run(label):
    ds = label.split("-")[1]
    if task_cpus() != 1:
        raise ValueError("Single evaluator only")
    dest = REC / "results" / label
    dest.mkdir()
    times, original, sources = {}, [], []
    with timed(times, "read"):
        d = Dataset(ds)
    refs = {ref.name:ref for ref in d.refs if ref.name in ENDPOINTS}
    previous = {(r["endpoint"],r["configuration"],int(r["index"])):r
                for r in rows(HERE/"R668_units.tsv")
                if r["configuration"] in OUR and r["dataset"] == ds}
    n = len(previous)
    for key in OUR:
        with timed(times, key):
            for arm, e, record, sha in ours(d, key):
                if e not in refs:
                    continue
                data = list(units(key, refs[e], record, previous if arm == "recovery" else None))
                if arm == "control":
                    original.extend(data)
                sources.append(dict(arm=arm, configuration=key, endpoint=e, sha=sha, units=len(data)))
    if previous or not n or len(original) != n or len(sources) != 2*len(refs)*len(OUR):
        raise ValueError("Missing or duplicated reference units")
    table(dest/"units.tsv", original)
    table(dest/"sources.tsv", sources)
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], times=times,
          script=digest(__file__), reader=digest(HERE/"matched_calls.py"),
          recovery=digest(HERE/"R668_units.tsv"),
          files={k:digest(dest/k) for k in ("units.tsv","sources.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
