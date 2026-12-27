"""R666. Keep the offline R153..155 evaluator and supply R660 native pairs."""
import shutil
import sys
from unittest.mock import patch

import official_recall as official
from common import REC,digest,read
import expansion_outcomes as study
from panel import rows

PIN = "8405c85224ef9dbf41d4baf8d72c1a2b4a1854e7f0af2d3d83f303a898b31df0"
CELLS = REC/"results/R662-qfo"
REFERENCE = REC/"results/R660-qfo"


def expected(records,source,count):
    fixed = [r for r in records if r["cell"]=="original_phy"]
    if (len(fixed)!=3 or {r["endpoint"] for r in fixed}!={"VGNC","SwissTrees","TreeFam-A"}
            or any(r["unit"]!="native" or r["source_sha"]!=source or int(r["pairs_outside_final_groups"])!=0
                   or int(r["predicted_cross_species_pairs"])!=count for r in fixed)):
        raise ValueError("Unexpected input source or unit")
    return {r["endpoint"]:r for r in fixed}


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
    estimates = expected(rows(CELLS/"cells.tsv"),evidence,len(pairs))
    return d,groups,pairs,estimates,digest(rc)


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
