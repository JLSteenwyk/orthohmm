"""R826. Identify reference inputs by role, independently of scorer outputs."""
from pathlib import Path

from common import ARCHIVE, HERE, digest, read
from report import table


def roots():
    case = ARCHIVE/"benchmarks/work/ygob_validation_v1/manifest.json"
    y = read(case)["reference"]
    if y["sha256"]!=digest(Path(y["path"])):
        raise ValueError("Different pillars")
    return dict(ob=ARCHIVE.parent.parent/"Open_Orthobench/BENCHMARKS/RefOGs",
                three=ARCHIVE/"three_kingdoms/busco",ygob=Path(y["path"]).parent,
                qfo=ARCHIVE/"qfo_benchmark/benchmark-webservice/reference_data/2020")


def sources(places):
    og = places["ob"]
    names = {p.name for p in og.glob("RefOG*.txt")}
    excluded = {p.name for p in (og/"low_certainty_assignments").glob("RefOG*.txt")}
    if len(names)!=70 or len(excluded)!=11 or not excluded<=names:
        raise ValueError("Unexpected OrthoBench reference inventory")
    files = dict(ob=sorted(names)+["low_certainty_assignments/"+k for k in sorted(excluded)],
                 three=["reference_orthogroups.txt"],ygob=["reference_groups.json"],
                 qfo=["mapping.json.gz","vgnc-orthologs.txt.gz","ReconciledTrees_SwissTrees.drw",
                      "ReconciledTrees_TreeFam-A.drw"])
    for label,keys in files.items():
        for key in keys:
            p = places[label]/key
            if not p.is_file() or p.stat().st_size<1:
                raise ValueError(key)
            yield dict(study=label,source=key,size=p.stat().st_size,sha256=digest(p))


def run():
    table(HERE/"R826_sources.tsv",list(sources(roots())))


if __name__=="__main__":
    run()
