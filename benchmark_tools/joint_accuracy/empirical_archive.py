"""J028. Authenticate and reproduce only the two archived predictions."""
import argparse
import numpy as np

import joint_runs
import empirical_metrics as metrics
import fresh_verify
import raw_sources
from common import HERE, REC, digest, frozen, read, timed
from joint_evidence import base,code,finish
from report import table
from empirical_metrics import cli,raw_score,reference

INDEX = ("R696_inputs.tsv","R696_products.tsv","R826_sources.tsv","R827_scores.tsv",
         "R493_deltas.tsv","R1034_scores.tsv","R138_frozen.json")
SOURCES = {"qfo":(144,139),"ygob":(141,140),"ob":(145,142),"three":(146,143)}


def recovery(ds,mode):
    no = SOURCES[ds][cli.MODES.index(mode)]
    return REC/("production" if no==139 else "confirmation")/f"R{no}-{ds}-{mode}"


def driver():
    return code(__file__,metrics,metrics.ygob,metrics.overlap_units,metrics.overlap_check,
                reference,metrics.scores,raw_sources,raw_score,metrics.direct_groups,
                raw_score.direct_qfo,cli,fresh_verify,joint_runs)


def one(file,**filters):
    row, = [r for r in cli.rows(file+".tsv") if all(r[k]==v for k,v in filters.items())]
    return row


def same(record,expected):
    for key,value in record.items():
        if str(value)!=expected[key]:
            raise ValueError(f"Archive differs at {key}: {value} != {expected[key]}")


def validate(study,mode,arm,root):
    inputs,record = cli.reference(study,mode,arm)
    if read(root/"manifest.json")["inputs"]!=inputs:
        raise ValueError("Different input manifest")
    return cli.validate(root/"out",record)


def predictions(root,d,mode,arm):
    names,sp = metrics.observed(root)
    if d.names!=names or not np.array_equal(d.sp,sp):
        raise ValueError("Different index order")
    groups = fresh_verify.projected_groups(root,d.ids)
    pairs = None
    if mode=="phy":
        pairs = reference.native_pairs(root/"out"/cli.PAIRS,d.ids,d.sp)
        if arm=="recovery":
            fresh_verify.checked_projection(root/"out",d.ids,d.sp,groups,pairs)
        else:
            for start in range(0,len(pairs),262144):
                u,v = np.divmod(pairs[start:start+262144],d.n)
                if np.any(groups[u]!=groups[v]):
                    raise ValueError("Native call across roots")
    return groups,pairs


def direct(study,mode,arm,root):
    method = "OrthoHMM2-"+mode.title()
    data = study.read(method,arm,root/"out")
    for row in data:
        expected = one("R827_scores",dataset=study.study,configuration=method,arm=arm,
                       endpoint=row["endpoint"])
        same(row,expected)
    if len(data)!=len({r["endpoint"] for r in data}):
        raise ValueError("Repeated reference")
    return {r["endpoint"]:r for r in data}


def check_stored(mode,arm,stats,genes):
    method = "OrthoHMM2-"+mode.title()
    side = "original" if arm=="control" else "recovery"
    for entry in stats:
        endpoint = entry["endpoint"]
        if endpoint!="YGOB":
            wanted = one("R493_deltas",mode=mode,endpoint=endpoint)
            metrics.check_axes(entry,{k:wanted[k+"_"+side] for k in metrics.RATES})
            if entry["tp"]+entry["fn"]!=int(wanted["positive_n"]):
                raise ValueError("Changed positive denominator")
    for state,row in genes.items():
        same(row,one("R1034_scores",source="local",configuration=method,arm=arm,singletons=state))


def readback(ds,mode,arm,root,d,study):
    independent = direct(study,mode,arm,root)
    groups,pairs = predictions(root,d,mode,arm)
    stats,genes,objects = metrics.measure(d,study,groups,pairs,independent)
    check_stored(mode,arm,stats,genes)
    return stats,genes,objects


def run(dest,ds,mode):
    dest.mkdir()
    clock = {}
    initial = driver()
    pins = {key:digest(HERE/key) for key in INDEX}
    with timed(clock,"upstream"):
        src = recovery(ds,mode)
        upstream = fresh_verify.inputs(src)
        if (ds,mode)!=(upstream["dataset"],upstream["mode"]):
            raise ValueError("Unexpected provenance")
    with timed(clock,"references"):
        study = raw_score.Study(ds,src/"input",raw_sources.roots()[ds])
        d = metrics.dataset(ds,study.owners)
    files,measures,gene_rows = [],[],[]
    for arm,root in (("control",frozen(ds,mode)),("recovery",src)):
        keys = dict(dataset=ds,mode=mode,arm=arm)
        with timed(clock,arm+":inventory"):
            product = validate(ds,mode,arm,root)
            files.append(dict(**keys,genes=d.n,inputs=study.input_sha,**product))
        with timed(clock,arm+":measure"):
            stats,genes,_ = readback(ds,mode,arm,root,d,study)
            measures.extend(dict(**keys,**item) for item in stats)
            gene_rows.extend(dict(**keys,singletons=k,**item) for k,item in genes.items())
    if driver()!=initial or pins!={key:digest(HERE/key) for key in INDEX}:
        raise ValueError("Changed audit inputs")
    table(dest/"files.tsv",files)
    table(dest/"scores.tsv",measures)
    if gene_rows:
        table(dest/"overlap.tsv",gene_rows)
    finish(dest,clock,pins,initial,dataset=ds,mode=mode,upstream=upstream)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("label")
    p.add_argument("index",type=int,choices=range(8))
    a = p.parse_args()
    run(base()/a.label,("ob","ygob","three","qfo")[a.index//2],cli.MODES[a.index%2])
