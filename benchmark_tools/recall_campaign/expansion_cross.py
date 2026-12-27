"""R665: two-order effects of family composition and guide choice."""
import math
import os
import sys

import expansion_outcomes as goals
import expansion_guide as guides
from common import REC,digest,read,write
from panel import rows
from report import table


AA,AB,BA,BB = CELLS = ("original_phy","original_expanded_guide","expanded_original_guide","expanded_phy")
COMPARISONS = ((AA,BB),(AA,AB),(AA,BA),(AB,BB),(BA,BB))


def products(d):
    for cell,job,branch,script in ((AA,"R660","original",goals.phy.__file__),
                                    (AB,"R663","original",guides.__file__),
                                    (BA,"R664","expanded",guides.__file__),
                                    (BB,"R661","expanded",goals.phy.__file__)):
        yield cell,*goals.read_phy(d,job,branch,script)


def effects(a,b,c,d):
    # a = original group, original guide; b = same group under expanded guide.
    joint = d-a
    family_early, family_late = c-a,d-b
    guide_early, guide_late = b-a,d-c
    family = (family_early+family_late)/2
    guide = (guide_early+guide_late)/2
    interaction = (d-c)-(b-a)
    if not math.isclose(family+guide,joint,rel_tol=0,abs_tol=1e-14):
        raise ValueError("Nontelescoping effects")
    return dict(change=joint,family_first=family_early,family_last=family_late,
                guide_first=guide_early,guide_last=guide_late,family=family,guide=guide,
                interaction=interaction)


def consistency(label):
    data = []
    for job in ("R663","R664"):
        folder = REC/f"results/{job}-{label}"
        guide, = rows(folder/"guides.tsv")
        data.append(guide)
    x,y = data
    fields = ("different_clades","taxa","shared_clades")
    if (any(x[k]!=y[k] for k in fields) or
            any(x["donor_"+k]!=y["home_"+k] or y["donor_"+k]!=x["home_"+k]
                for k in ("guide","clades","nested")) or
            (x["home"],x["donor"])!=(y["donor"],y["home"])):
        raise ValueError("Guide swap not reciprocal")
    return int(x["different_clades"])


def run(name):
    label = name.split("-")[1]
    dest = REC/"results"/name
    dest.mkdir()
    d = goals.dataset(label)
    metrics, contrasts = goals.evaluate(d,products(d),CELLS,COMPARISONS)
    rf = consistency(label)
    base = REC/f"results/R662-{label}"
    if (digest(base/"cells.tsv")!=read(base/"verified.json")["files"]["cells.tsv"]
            or digest(goals.__file__)!=read(base/"verified.json")["script"]):
        raise ValueError("Changed independent effects")
    stored = {(r["cell"],r["endpoint"]):r for r in rows(base/"cells.tsv")}
    summary = []
    for ep in sorted({r["endpoint"] for r in metrics}):
        values = {r["cell"]:r for r in metrics if r["endpoint"]==ep}
        for k in (*goals.PRF,"tp","fp","fn","predicted_cross_species_pairs","groups","singletons"):
            a,b,c,e = [values[x][k] for x in CELLS]
            if float(stored[AA,ep][k])!=a or float(stored[BB,ep][k])!=e:
                raise ValueError("Not the same contrast")
            summary.append(dict(endpoint=ep,measure=k,different_clades=rf,**effects(a,b,c,e)))
    table(dest/"cells.tsv",metrics)
    table(dest/"differences.tsv",contrasts)
    table(dest/"effects.tsv",summary)
    write(dest/"verified.json",dict(dataset=label,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          files={k:digest(dest/k) for k in ("cells.tsv","differences.tsv","effects.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
