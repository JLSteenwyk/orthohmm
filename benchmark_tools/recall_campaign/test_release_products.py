"""Exercise the standalone cohort checks with deliberately altered receipts."""
from collections import defaultdict

import pytest

import release_products as v
import small_panel
import startup_cost as c
from endpoint_tables import keyed
from timing_statistics import spread
from validation_register import records


def trial():
    # Use the prior measurement layout only as a test fixture. Nothing
    # written here, including launch times and job identifiers, is real.
    src = keyed(records("R179_records",size="4",mode="seq"),"block","arm")
    planned = v.plan("R614")
    observed,stages = [],[]
    for i,p in enumerate(planned):
        base = src[p["block"],p["arm"]]
        row = dict(base,**{k:p[k] for k in ("run","version","position","freeze")})
        row.update(prior=base["receipt"],receipt="test"+str(i),job=str(i+1),
                   samples_sha256="sample"+str(i),launch_time=str(10000*(i+1)))
        for old in records("R179_stages",run=base["run"]):
            stages.append(dict(stage=old["stage"],wall_s=old["seconds"],cpu_s=old["cpu_s"],
                               peak_tree_rss=old["rss_bytes"],run=p["run"],version=p["version"],
                               dataset=p["dataset"],block=p["block"]))
        observed.append(row)
    return planned,observed,stages


def test_baseline_fixture():
    p,r,s = trial()
    out = c.components(p,r,s,0)
    assert len(out)==9 and all((x["recovery_wall_s"]==0)==(x["version"]=="original") for x in out)
    with pytest.raises(ValueError,match="timing"):
        c.components(p,r,s,20000)
    with pytest.raises(ValueError,match="Missing stage"):
        c.components(p,r,s[1:],0)


@pytest.mark.parametrize("key,value",[
    ("job","1"),("launch_time","10001"),("freeze","test"),("search_data","test"),
    ("samples_sha256","sample0"),("pilot","True"),("other_busy_cores","nan"),
    ("task_memory_peak_bytes",str(128*2**30+1)),("mode","phy"),("version","original"),
    ("groups","0"),("missing_taxon_search_s","0"),("prior","test"),
])
def test_fails_modified_run(key,value):
    planned,actual,detail = trial()
    actual[1][key] = value
    with pytest.raises(ValueError):
        c.components(planned,actual,detail,0)


def test_independent_contrasts_and_substitutions():
    _,data,_ = trial()
    for i,r in enumerate(data):
        r["wall_s"] = str(float(r["wall_s"])*(i+1))
    ratios = list(small_panel.compare(data))
    by = defaultdict(list)
    for r in ratios:
        by[r["version"],r["reference"],r["metric"]].append(r["ratio"])
    raw = [dict(version=a,reference=b,metric=k,**spread(v)) for (a,b,k),v in by.items()]
    assert len(c.ratios(data,ratios,raw))==17
    raw[0]["mad"]+=1
    with pytest.raises(ValueError,match="summary"):
        c.ratios(data,ratios,raw)
    ratios[0]["other_busy"]="-100"
    with pytest.raises(ValueError,match="within-block"):
        c.ratios(data,ratios,raw)


def test_deployment_grid_and_digest_names():
    a = keyed(records("R696_products",arm="recovery"),"source")
    b = keyed(records("R222_ledger"),"experiment")
    for p in v.plan("R540"):
        x,y = a[p["control"],],b[p["control"],]
        tree = "a"*64 if p["mode"]=="phy" else "NA"
        row = dict(x,run=p["run"],control=p["control"],job="1",prior_job=y["job"],
                   prior=y["execution"],prior_cpus=y["cpus"],native=y["pairs"],
                   search_data=y["search"],singletons=y["singletons"],partition=y["partition"],
                   output=y["output"],receipt="b"*64,trees=tree,alignments=tree)
        product = v.product(row,x,y)
        assert (product["group_pairs"] if p["mode"]=="phy" else product["native_pairs"])=="NA"
        row["scientific_files"]="c"*64
        with pytest.raises(ValueError,match="scientific_files"):
            v.product(row,x,y)
