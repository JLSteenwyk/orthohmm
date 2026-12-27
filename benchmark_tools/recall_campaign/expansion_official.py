"""R666. Keep the offline R153..155 evaluator and supply R660 native pairs."""
import shutil
import sys
from unittest.mock import patch

import numpy as np

import official_recall as official
from common import REC,WORKING,digest,frozen,labels,read,read_groups
import expansion_outcomes as study
from panel import rows

PIN = "8405c85224ef9dbf41d4baf8d72c1a2b4a1854e7f0af2d3d83f303a898b31df0"
CELLS = REC/"results/R662-qfo"
REFERENCE = REC/"results/R660-qfo"


def expected(records,source,count,outside=0):
    fixed = [r for r in records if r["cell"]=="original_phy"]
    if (not 0<=outside<=count or len(fixed)!=3 or {r["endpoint"] for r in fixed}!={"VGNC","SwissTrees","TreeFam-A"}
            or any(r["unit"]!="native" or r["source_sha"]!=source or int(r["pairs_outside_final_groups"])!=outside
                   or int(r["predicted_cross_species_pairs"])!=count for r in fixed)):
        raise ValueError("Unexpected input source or unit")
    return {r["endpoint"]:r for r in fixed}


def check_calls(seed,roots,calls):
    # No satellite constraints in this arm. Pair events are local to the
    # input family, but may cross root groups split by a nested duplication.
    a,b = np.divmod(calls,len(seed))
    if len(roots)!=len(seed) or np.any(seed[a]!=seed[b]):
        raise ValueError("Crosses input family")
    return int(np.count_nonzero(roots[a]!=roots[b]))


def projection(mode,arm,sha):
    if ((mode,arm)!=("phy","original") or digest(REFERENCE/"verified.json")!=sha
            or digest(official.__file__)!=PIN):
        raise ValueError("Wrong comparison")
    rc = CELLS/"verified.json"
    v = read(rc)
    if (v["script"]!=digest(study.__file__) or v["dataset"]!="qfo"
            or digest(CELLS/"cells.tsv")!=v["files"]["cells.tsv"]):
        raise ValueError("Changed independent estimates")
    d = study.dataset("qfo")
    groups,pairs,evidence = study.read_phy(d,"R660","original",study.phy.__file__)
    if evidence!=sha:
        raise ValueError("Wrong membership source")
    path = frozen("qfo","seq")/"out"/WORKING/study.src.CLUSTERS
    if digest(path)!=study.phy.spec("qfo")["seed_sha"]:
        raise ValueError("Changed input families")
    seeds = labels(read_groups(path,d.ids),d.n)
    outside = check_calls(seeds,groups,pairs)
    estimates = expected(rows(CELLS/"cells.tsv"),evidence,len(pairs),outside)
    print("native pairs outside root groups",outside,flush=True)
    # The serializer checks co-membership, never converts to group closure.
    return d,seeds,pairs,estimates,digest(rc)


def run(name):
    if shutil.disk_usage(REC).free<220*1024**3:
        raise ValueError("Defer for disk budget")
    dest = REC/"official"/name
    dest.mkdir()
    sha = digest(REFERENCE/"verified.json")
    with patch.object(official,"projected",projection):
        official.evaluate(dest,"phy","original",sha,{})


if __name__=="__main__":
    run(sys.argv[1])
