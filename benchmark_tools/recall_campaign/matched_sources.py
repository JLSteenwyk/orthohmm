"""R667: bind post-lock diagnostics to all archived non-OrthoHMM predictions."""
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

from common import HERE, REC, read, digest, task_cpus, write
from panel import SOURCE, load, verify_table
from report import table


BASE = HERE.parent/"results"
CURRENT = BASE/"current_benchmark_scores_20260926_v2/manifest.json"
QFO = BASE/"qfo_corrected_comparison_20260926_v7/manifest.json"
OF = BASE/"hillclimb_campaign_completion_audit_20261016/orthofinder_group_stage_memberships.json"
LAST = SOURCE.parent/"ledger.json"
PINS = {CURRENT:"8d56dae74721c4530ab2b86c5008b2d0ebac07878e574fd85b1ad84e4b908f07",
        QFO:"042aa221d01554114a1b0b413ca3e2ff56dad5f8c06362c69a1bf49f2de642fc",
        OF:"0786a116c9819e012dc44975b7374225ae31b26f45610d6fe17861229eaa5041",
        LAST:"7a6398657cd2a13dae1dfd158cbdd903dc17ec029e56de7e63952dd70dac16fd"}
MAP = {"orthofinder_3_1_5_full":"OrthoFinder-Phy","orthofinder_3_1_5_sequence_only":"OrthoFinder-Seq",
       "sonicparanoid_2_0_9":"SonicParanoid","proteinortho_6_3_6":"ProteinOrtho",
       "fastoma_0_3_5":"FastOMA","orthomcl_1_4":"OrthoMCL","broccoli":"Broccoli","hieranoid":"Hieranoid 2"}
DATA = {"OrthoBench":"ob","ThreeKingdoms":"three","QfO":"qfo"}


def checked(record):
    p = Path(record["path"])
    if p.stat().st_size!=record["bytes"] or digest(p)!=record["sha256"]:
        raise ValueError("Raw source changed: "+str(p))
    return p


def inventory(scope):
    verify_table()
    if set(load())!={*MAP.values(),"OrthoHMM2-Phy","OrthoHMM2-Seq"} or scope not in DATA.values():
        raise ValueError("Wrong comparison panel")
    for path,sha in PINS.items():
        if digest(path)!=sha:
            raise ValueError("Source document changed")
    if scope=="qfo":
        for r in read(QFO)["methods"]:
            if r["key"] in MAP:
                conversion = read(checked(r["conversion"]))
                if (r["retained_pairs"]!=conversion["retained_pairs"] or
                        conversion["retained_pairs"]!=conversion["total_pairs"]-conversion["removed_mapping_pairs"]):
                    raise ValueError("QfO conversion disagreement")
                yield r["key"],"pairs",conversion["filtered_pairs"],r["conversion"]["sha256"],r["retained_pairs"],None
    else:
        for r in read(CURRENT)["rows"]:
            key = r["key"]
            if key not in MAP:
                continue
            if scope=="three":
                parser = "of_native" if key=="orthofinder_3_1_5_full" else "flat"
                yield key,parser,r["three_kingdoms"]["groups"],PINS[CURRENT],None,None
            elif key=="orthofinder_3_1_5_full":
                yield key,"of_native",read(OF)["rows"]["OrthoBench"]["checked"][4],PINS[OF],None,None
            else:
                audit = r["orthobench_supplemental_readback"]
                yield key,audit["parser"],audit["prediction"],PINS[CURRENT],None,None
    for r in read(LAST)["runs"]:
        if DATA[r["dataset"]]!=scope:
            continue
        receipt = r["receipt"]
        raw = gzip.decompress((LAST.parent/receipt["path"]).read_bytes())
        if sha256(raw).hexdigest()!=receipt["sha256"] or len(raw)!=receipt["bytes"]:
            raise ValueError("Unexpected score receipt")
        score = json.loads(raw)
        if scope=="qfo":
            stage = score["stage"]
            yield r["method"],"pairs",stage["filtered_pairs"],receipt["sha256"],stage["mapped_pairs"],None
        else:
            groups = score["sources"][2]
            if Path(groups["path"]).name!="orthogroups.txt":
                raise ValueError("Wrong native group file")
            yield r["method"],"named",groups,receipt["sha256"],score["groups"],len(score["overlapping_members"])


def verify(scope):
    seen = set()
    for key,parser,f,source,count,overlap in inventory(scope):
        if key in seen or (scope=="qfo")!=(parser=="pairs"):
            raise ValueError("Duplicate or wrong source")
        seen.add(key)
        p = checked(f)
        row = dict(study=scope,configuration=MAP[key],source=key,parser=parser,filename=p.name,
                   size=f["bytes"],sha256=f["sha256"],receipt=source,expected=count,overlap=overlap)
        yield row,p
    if seen!=set(MAP):
        raise ValueError("Not all eight external arms are accounted for")


def run(name):
    if task_cpus()!=1 or not name.endswith("-all"):
        raise ValueError("Require 1 core")
    dest = REC/"results"/name
    dest.mkdir()
    outputs = [r for scope in DATA.values() for r,p in verify(scope)]
    table(dest/"inventory.tsv",outputs)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="all",script=digest(__file__),
                                  files={"inventory.tsv":digest(dest/"inventory.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
