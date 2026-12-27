"""Read matched production files again to obtain family-wise additions and losses."""
import os
import sys

import matched_calls as cli
from common import HERE, REC, digest, task_cpus, write
from endpoint_tables import keyed
from panel import rows
from report import table
from validation_register import check, movement, verify_counts


TARGET = {"ob": "OrthoBench", "three": "Three Kingdoms", "qfo": "SwissTrees"}


def audit(key, endpoint, records):
    mode = key.rsplit("-", 1)[1].lower()
    x = {arm: v for arm, e, v, _ in records if e == endpoint}
    a, b = x["control"], x["recovery"]
    if a.ref is not b.ref:
        raise ValueError("Different family order")
    old = a.components(a.tp & ~b.tp, a.fp - b.fp, a.tp & b.tp)
    new = b.components(b.tp & ~a.tp, b.fp - a.fp, b.tp & a.tp)
    retained = a.components(a.tp & b.tp, a.fp & b.fp, ~a.tp & a.ref.positive)
    units = []
    for arm, ref in (("control", "R694b_units"), ("recovery", "R668_units")):
        observed = keyed((r for r in rows(HERE / (ref + ".tsv")) if
                         r["endpoint"] == endpoint and r["configuration"] == key), "index")
        if len(observed) != len(old):
            raise ValueError("Different family inventory")
        units.append(observed)
    result = []
    for i in range(len(old)):
        changes = dict(retained_tp=retained[i, 0], retained_fp=retained[i, 1],
                       added_tp=new[i, 0], added_fp=new[i, 1], lost_tp=old[i, 0], removed_fp=old[i, 1])
        before, after = (u[str(i),] for u in units)
        verify_counts(changes, before, after)
        check(before["weight"], after["weight"], "weight")
        result.append(dict(mode=mode, endpoint=endpoint, index=i, weight=before["weight"],
                           positives=float(before["tp"]) + float(before["fn"]), **changes))
    target, = (r for r in rows(HERE / "R719_contrasts.tsv")
               if r["mode"] == mode and r["setting"] == endpoint)
    for field, value in movement(target).items():
        check(sum(r[field] for r in result), value, field)
    return result


def run(label):
    if task_cpus() != 1:
        raise ValueError("One core required")
    ds = label.split("-")[1]
    out = REC / "results" / label
    out.mkdir()
    d = cli.Dataset(ds)
    records = []
    for key in cli.OUR:
        records.extend(audit(key, TARGET[ds], cli.ours(d, key)))
    dest = out / "moves.tsv"
    table(dest, records)
    write(out / "verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"],
          reader=digest(cli.__file__), driver=digest(__file__), source=digest(HERE / "R719_contrasts.tsv"),
          files={dest.name: digest(dest)}))


if __name__ == "__main__":
    run(sys.argv[1])
