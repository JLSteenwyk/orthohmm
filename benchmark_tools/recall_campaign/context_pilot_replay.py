"""R544p: replay the cost sample without reference labels before final comparisons."""
import os
import sys

import numpy as np

import context_evidence as e
from common import REC, digest, write, timed
from panel import rows
from report import table
from screen_report import cost


def run(ds, dest):
    e.ct.ft.validate()
    dest.mkdir()
    folder = REC/f"results/R544b-{ds}"
    clock = {}
    with timed(clock, "inputs"):
        d = e.ct.scope.ContextInput(ds)
        ctx, _, stamp = e.ct.load_roster(d)
        tree, config, seq, sp, settings = e.ct.setup(d, stamp)
        del seq
    with timed(clock, "pilot"):
        results, _, seen, _, _ = e.read_run(d, folder, tree, config, sp, settings, ctx, "pilot")
        pilot = ctx["pilot"][ctx["block"]]
        if not np.array_equal(seen, pilot):
            raise ValueError("Pilot roster mismatch")
        stat = cost(folder/"verified.json")
        workload = list(rows(folder/"work.tsv"))
        observed = sum(float(r["sum_wall_s"]) for r in workload)
        estimate = sum(float(r["weighted_wall_s"]) for r in workload)
        space = sum(p.stat().st_size for p in folder.rglob("*") if p.is_file())
        active = np.isin(ctx["regime"][ctx["block"]], [1,2])
        if (len(results) != int(ctx["pilot"].sum()) or
                sum(int(r["genes"]) for r in workload) != int(seen.sum()) or
                sum(int(r["represented"]) for r in workload) != int(ctx["weights"].sum())):
            raise ValueError("Inconsistent stratum counts")
        record = dict(contexts=len(results), genes=int(seen.sum()), active_genes=int(active.sum()),
                      scheduled=int(ctx["weights"].sum()), pilot_job=stat["job"],
                      pilot_job_cpu_s=stat["job_cpu_s"], pilot_families_s=observed,
                      estimated_families_s=estimate, pilot_bytes=space,
                      per_gene_projection_bytes=round(space*active.sum()/seen.sum()))
        print(record, flush=True)
        table(dest/"estimates.tsv",[record])
    write(dest/"verified.json",dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], clock=clock,
          source=digest(folder/"verified.json"), code=digest(__file__), checker=digest(e.__file__),
          files={"estimates.tsv":digest(dest/"estimates.tsv")}))


if __name__=="__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2])
