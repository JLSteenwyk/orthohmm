"""R977. Recheck deployment products without treating the runs as timing replicates."""
from math import isfinite
from string import hexdigits

from common import HERE, digest, read
from endpoint_tables import keyed
from report import table
from validation_register import records


DATASETS = ("ob","qfo","three","ygob")
BASIC = {"search","profile_expansion","edge_thresholds","network_edges",
         "clustering","refinement","orthogroup_materialization"}
EXTRA = {"missing_taxon_search","family_recovery"}
TREES = {"phylogeny","phylogeny_candidates"}
RESOURCES = ("wall_s","cpu_s","peak_anon_bytes","task_memory_peak_bytes","peak_rss_bytes")
PLANS = {"R540":"77e9e7e51d0ef752d64bdb3f4e872cd050554023f469f42bb1497bdd20b2cc54",
         "R614":"bdf1f613a53471237807d4f762d9983d059b7fc037c20dfab7af4e3d0e52c53d"}


def same(a,b,names):
    for field in names:
        if a[field]!=b[field]:
            raise ValueError(("Contradiction",field,a[field],b[field]))


def plan(label):
    tag = label+"_plan"
    if digest(HERE/(tag+".tsv"))!=PLANS[label]:
        raise ValueError("Plan changed")
    rows = records(tag)
    for r in rows:
        if r["cpus"]!="32" or r["memory_gib"]!="128":
            raise ValueError("Resource budget")
        if r["arm"]=="candidate":
            path = HERE/("R540_frozen.json" if r["receipt"]=="release01.json" else "R138_frozen.json")
            build = read(path)
            if (digest(path)!=r["freeze"] or build["app"]!=r["app"] or
                    build["status"]!="frozen" or build["dirty"]):
                raise ValueError("Different package")
    return rows


def schedule(planned,results,stages,after=0.):
    if not planned or len(planned)!=len(results):
        raise ValueError("Incomplete comparison")
    jobs = set()
    by = keyed(stages,"run","stage")
    for spec,row in zip(planned,results,strict=True):
        same(spec,row,("run","dataset","mode","freeze"))
        recover = spec["arm"]=="candidate"
        phy = spec["mode"]=="phy"
        if row["pilot"]!="False" or row["recovery"]!=str(recover):
            raise ValueError("Wrong mode")
        start = float(row["launch_time"])
        if (row["job"] in jobs or not row["job"].isdigit() or not isfinite(start)
                or start<after):
            raise ValueError("Job timing, identity or order")
        jobs.add(row["job"])
        for k in RESOURCES+("other_busy_cores","busy_siblings","utilization"):
            x = float(row[k])
            if not isfinite(x) or x<0 or (k in RESOURCES and not x):
                raise ValueError(("Bad measurement",k))
        if int(row["task_memory_peak_bytes"])>128*2**30:
            raise ValueError("Memory budget exceeded")
        after = start+float(row["wall_s"])
        for name in BASIC | (EXTRA if recover else set()) | (TREES if phy else set()):
            item = by.pop((row["run"],name),None)
            if not item:
                raise ValueError(("Missing stage",name))
            for k in ("dataset","block","version","job"):
                if k in item and item[k]!=row[k]:
                    raise ValueError(("Wrong stage attribution",k))
            for k in ("wall_s","cpu_s","peak_tree_rss"):
                if not isfinite(float(item[k])) or float(item[k])<0:
                    raise ValueError(("Stage metric",name,k))
            if name+"_s" in row and row[name+"_s"]!=item["wall_s"]:
                raise ValueError("Inconsistent measured time")
        for stage in ("family_recovery","missing_taxon_search","phylogeny"):
            if (row[stage+"_s"]!="NA")!=(phy if stage=="phylogeny" else recover):
                raise ValueError("Wrong stage inventory")
    if by:
        raise ValueError("Extra stages")
    return after


def product(r,prior,ledger):
    same(r,ledger,("dataset","mode","genes","singletons","edges","partition","output","tree","events"))
    same(r,prior,("dataset","mode","genes","groups","edges","tree","evidence","events",
                  "scientific_files","file_count"))
    same(prior,ledger,("app","input_sha","search","membership","pairs","cpus"))
    for k,x in {"prior_job":"job","prior":"execution","prior_cpus":"cpus","groups":"orthogroups",
                "native":"pairs","search_data":"search","evidence":"recovery"}.items():
        if r[k]!=ledger[x]:
            raise ValueError(("Ledger mismatch",k))
    if (r["control"]!=prior["source"] or ledger["experiment"]!=prior["source"]
            or prior["arm"]!="recovery" or r["prior_job"]!=prior["job_number"]):
        raise ValueError("Original source mismatch")
    for k in ("receipt","search_data","output","scientific_files","edges","partition","tree",
              "native","evidence","events","trees","alignments"):
        if r["mode"]=="seq" and k in ("tree","native","evidence","events","trees","alignments"):
            if r[k]!="NA":
                raise ValueError(("Unexpected phylogenetic product",k))
        elif len(r[k])!=64 or any(x not in hexdigits for x in r[k]):
            raise ValueError(("Absent product digest",k))
    return dict(run=r["run"],dataset=r["dataset"],mode=r["mode"],job=r["job"],prior=r["control"],
                prior_job=r["prior_job"],prior_cpus=r["prior_cpus"],cpus=32,proteins=r["genes"],
                groups=r["groups"],files=r["file_count"],match=True,
                trees=ledger["gene_trees"],
                native_pairs=ledger["packed_pairs"] if r["mode"]=="phy" else "NA",
                group_pairs=ledger["packed_pairs"] if r["mode"]=="seq" else "NA",
                digest=r["scientific_files"])


def assess(planned,observed,detail,expected=DATASETS):
    if [(d,m) for d in expected for m in ("seq","phy")]!=[(r["dataset"],r["mode"]) for r in planned]:
        raise ValueError("Full deployment grid expected")
    stop = schedule(planned,observed,detail)
    a = keyed(records("R222_ledger"),"experiment")
    b = keyed(records("R696_products",arm="recovery"),"source")
    rows = []
    for spec,r in zip(planned,observed,strict=True):
        same(spec,r,("control","prior","app","scope"))
        if spec["scope"]!="implementation_only":
            raise ValueError("Not deployment")
        key = r["control"],
        rows.append(product(r,b[key],a[key]))
    return rows,stop


def run():
    output,_ = assess(plan("R540"),records("R542_records"),records("R542_stages"))
    table(HERE/"R977_products.tsv",output)


if __name__=="__main__":
    run()
