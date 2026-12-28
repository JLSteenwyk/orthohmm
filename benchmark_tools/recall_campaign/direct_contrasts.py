"""R1011. Portable, within-block timing contrasts. Earlier runs anchor outputs only."""
from math import isfinite
from statistics import median
import re

from common import HERE, PIN, digest
from endpoint_tables import keyed
from report import table
from validation_register import records


STAMP = "7267a6460858b19068a9e208a3c9d16889f4d5de13e29a536a92936f9575d1c4"
ORDERS = ("abdc","bcad","cdba","dacb")
METHODS = {"a":"new-seq","b":"of-seq","c":"of-phy","d":"new-phy"}
NAMES = {"a":"OrthoHMM2-Seq","b":"OrthoFinder-Seq","c":"OrthoFinder-Phy","d":"OrthoHMM2-Phy"}
MEASURES = ("wall_s","cpu_s","task_memory_peak_bytes","peak_anon_bytes","peak_rss_bytes")
ACTIVITY = ("utilization","other_busy_cores","busy_siblings")
CONTRASTS = (("b","a"),("c","d"),("c","a"))
OF = ("Starting OrthoFinder v3.1.5","Done all-versus-all sequence search","Ran MCL","Done orthogroups",
      "Starting MSA/Trees","Done MSA/Trees","Starting STRIDE","Starting reconciliation and orthologues",
      "Done writing files")
OH = ("search","edge_thresholds","network_edges","clustering","profile_expansion","refinement",
      "missing_taxon_search","family_recovery","orthogroup_materialization","phylogeny_candidates","phylogeny")
COMMON = ("genes","groups","partition","output")
CORE = ("search_data","edges","scientific_files")
FIELDS = {"a":CORE, "b":("mcl",), "c":("mcl","pairs","tree","pair_set","rooted_topology","distinct_pairs"),
          "d":CORE+("pairs","tree","events","evidence","candidates","gene_trees","alignments")}


def sha(value):
    return bool(re.fullmatch("[a-f0-9]{64}",value))


def design():
    if digest(HERE/"R1009_plan.tsv")!=STAMP:
        raise ValueError("Timing plan has changed")
    plan = records("R1009_plan")
    frozen = digest(HERE/"R138_frozen.json")
    if len(plan)!=16:
        raise ValueError("Missing measurement slot")
    for k,letter in enumerate("".join(ORDERS)):
        i,j = divmod(k,4)
        block = "ABCD"[i]
        spec = dict(block=block,position=str(j+1),configuration=NAMES[letter],method=METHODS[letter],
                    run="R1009-"+block.lower()+str(j+1),proteomes="4",genes="73266",cores="32",memory_gib="128",
                    freeze=frozen if letter in "ad" else PIN["panel_sha256"])
        if not spec.items()<=plan[k].items():
            raise ValueError(("Treatment or order",k))
    return plan


def clocks(measures,stages):
    by_stage = keyed(stages,"run","stage")
    for m,letter in zip(measures,"".join(ORDERS),strict=True):
        cumulative = letter in "bc"
        style = "stages_elapsed_s" if cumulative else "stages_wall_s"
        names = {"a":OH[:9],"d":OH,"b":OF[:4],"c":OF}[letter]
        times = []
        for stage in names:
            r = by_stage.pop((m["run"],stage),None)
            if not r or r["job"]!=m["job"] or r["definition"]!=style:
                raise ValueError("Missing or incorrect stage")
            t = float(r["seconds"])
            # OrthoFinder records absolute timestamps to integer seconds.
            if not 0<=t<=float(m["wall_s"])+int(cumulative):
                raise ValueError("Stage outside measurement window")
            times.append(t)
        if cumulative and (times[0]!=0 or times!=sorted(times) or any(t%1 for t in times)):
            raise ValueError("Non-cumulative timestamps")
    if by_stage:
        raise ValueError("Unexpected stage")


def cores(raw):
    cpus = [int(v) for v in raw.split(",")]
    if len(cpus)!=32 or min(cpus)<0 or len(set(cpus))!=32:
        raise ValueError("Invalid CPU assignment")
    return set(cpus)


def measurements(plan,measures,earlier):
    for key in ("job","run","receipt","manifest","resources","samples_sha256"):
        seen = {r[key] for r in measures}
        if len(seen)!=16 or any(r.get(key) in seen for r in earlier):
            raise ValueError(("Reused measurement",key))
    settings = {}
    prior = 0.
    for i,(p,r) in enumerate(zip(plan,measures,strict=True)):
        launch,wall,cpu = (float(r[k]) for k in ("launch","wall_s","cpu_s"))
        if (not p.items()<=r.items() or r["plan"]!=STAMP or not r["job"].isdigit() or
                not all(sha(r[k]) for k in ("settings","receipt","manifest","resources","validation",
                                           "samples_sha256","native_log")) or
                settings.setdefault(r["method"],r["settings"])!=r["settings"] or
                int(r["free"])<(190 if i else 200)*2**30 or not isfinite(launch) or launch<prior or
                not all(isfinite(float(r[k])) for k in MEASURES+ACTIVITY) or min(wall,cpu)<=0 or
                min(int(r[k]) for k in MEASURES[2:])<=0 or
                float(r["utilization"])!=cpu/wall/32 or cores(r["logical_cpus"])&cores(r["siblings"])):
            raise ValueError(("Invalid timing or setting",p["run"]))
        prior = launch+wall


def references():
    oh = records("R179_records",size="4",arm="candidate")
    of = records("R178b_controls",size="4")
    data = {}
    for code,method in METHODS.items():
        old = ([r for r in of if r["method"]==method] if code in "bc"
               else [r for r in oh if method=="new-"+r["mode"]])
        ids = "123" if code in "bc" else "ABC"
        if sorted(r["block"] for r in old)!=list(ids):
            raise ValueError("Incorrect reference scope")
        data[code] = next(r for r in old if r["block"]==ids[0])
    return data


def outcomes(measures,products,refs):
    proof = keyed(products,"run","job")
    mapping = keyed(measures,"block","configuration")
    report = []
    for code,name in NAMES.items():
        ref = refs[code]
        group = []
        fields = COMMON+FIELDS[code]
        for b in "ABCD":
            m = mapping[b,name]
            r = proof.pop((m["run"],m["job"]))
            if (r["genes"]!=m["genes"] or {k for k,v in r.items() if v!="NA"}!=set(fields)|{"run","job"} or
                    any(not (int(r[k])>0 if k in ("genes","groups","distinct_pairs") else sha(r[k]))
                        for k in fields)):
                raise ValueError(("Incomplete scientific product",m["run"]))
            group.append(r)
        for k in fields:
            anchor = ref["native" if k=="pairs" and code=="d" else k]
            values = [r[k] for r in group]
            if anchor=="NA":
                raise ValueError("No applicable earlier output")
            report.append(dict(configuration=name,field=k,reference_job=ref["job"],reference=anchor,
                               **dict(zip("ABCD",values)),distinct=len(set(values)),matching=values.count(anchor)))
    if proof:
        raise ValueError("Unexpected product")
    return report


def describe(values):
    if len(values)!=4 or not all(isfinite(x) for x in values):
        raise ValueError("Need all four blocks")
    center = median(values)
    return dict(**dict(zip("ABCD",values)),n=4,median=center,minimum=min(values),maximum=max(values),
                mad=median(abs(x-center) for x in values))


def summaries(measures):
    group = keyed(measures,"block","configuration")
    observed,ratios = [],[]
    for name in NAMES.values():
        for metric in MEASURES+ACTIVITY:
            values = [float(group[b,name][metric]) for b in "ABCD"]
            observed.append(dict(configuration=name,metric=metric,**describe(values)))
    for num,den in CONTRASTS:
        for metric in MEASURES:
            values = [float(group[b,NAMES[num]][metric])/float(group[b,NAMES[den]][metric]) for b in "ABCD"]
            ratios.append(dict(numerator=NAMES[num],denominator=NAMES[den],metric=metric,**describe(values),
                               above_one=sum(v>1 for v in values),equal=values.count(1),below_one=sum(v<1 for v in values)))
    return observed,ratios


def run():
    vals = records("R1009_records")
    measurements(design(),vals,records("R179_records")+records("R178b_controls"))
    clocks(vals,records("R1009_stages"))
    report = outcomes(vals,records("R1010_scientific"),references())
    observed,ratios = summaries(vals)
    table(HERE/"R1011_outputs.tsv",report)
    table(HERE/"R1011_resources.tsv",observed)
    table(HERE/"R1011_ratios.tsv",ratios)


if __name__=="__main__":
    run()
