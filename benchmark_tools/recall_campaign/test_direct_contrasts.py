"""Portable comparison checks. Constructed measurements never enter the timing register."""
import hashlib

import pytest

import direct_contrasts as d


def fake(i):
    return hashlib.sha256(str(i).encode()).hexdigest()


def study():
    schedule = d.design()
    records = []
    for i,row in enumerate(schedule):
        data = dict(**row,job=str(i),free=str(200*2**30),plan=d.STAMP,settings=fake(row["method"]),
                    launch=str(100.+30*i),logical_cpus=",".join(map(str,range(32))),
                    siblings=",".join(map(str,range(32,64))),wall_s="20",cpu_s="160",
                    utilization="0.25",busy_siblings="11",other_busy_cores="51",peak_rss_bytes="200",
                    task_memory_peak_bytes="90",peak_anon_bytes="73")
        for k in ("receipt","samples_sha256","manifest","resources","validation","native_log"):
            data[k] = fake((i,k))
        records.append(data)
    return schedule,records


def test_design_and_measurement_boundaries():
    plan,rows = study()
    prior = d.records("R178b_controls")+d.records("R179_records")
    d.measurements(plan,rows,prior)
    with pytest.raises(ValueError):
        d.measurements(plan,rows,prior+[rows[2]])
    with pytest.raises(ValueError):
        d.measurements(plan,rows[:-1],prior)
    for change in (dict(position="1"),dict(settings=fake(0)),dict(genes="2"),dict(launch="130"),
                   dict(plan="other"),dict(utilization="0.5"),dict(peak_rss_bytes="0"),
                   dict(other_busy_cores="nan"),dict(samples_sha256=rows[0]["samples_sha256"]),
                   dict(logical_cpus=rows[0]["siblings"]),dict(job="0"),dict(validation="x")):
        broken = rows[:2]+[{**rows[2],**change}]+rows[3:]
        assert broken!=rows
        with pytest.raises(ValueError):
            d.measurements(plan,broken,prior)


def test_stage_definitions_and_bounds():
    _,rows = study()
    stages = []
    for row in rows:
        method = row["method"]
        cumulative = method.startswith("of-")
        names = {"of-seq":d.OF[:4],"of-phy":d.OF,"new-seq":d.OH[:9],"new-phy":d.OH}[method]
        for j,name in enumerate(names):
            stages.append(dict(run=row["run"],job=row["job"],stage=name,
                          definition="stages_elapsed_s" if cumulative else "stages_wall_s",
                          seconds=str(j if cumulative else 0.1)))
    d.clocks(rows,stages)
    for change in (dict(seconds="0"),dict(seconds="22"),dict(seconds="nan"),
                   dict(definition="stages_wall_s"),dict(job="99")):
        broken = stages[:-1]+[{**stages[-1],**change}]
        with pytest.raises(ValueError):
            d.clocks(rows,broken)
    with pytest.raises(ValueError):
        d.clocks(rows,stages[1:])


def test_raw_orthofinder_outputs_do_not_substitute_for_pair_sets():
    _,rows = study()
    refs = d.references()
    raw = []
    for m,letter in zip(rows,"".join(d.ORDERS),strict=True):
        fields = d.COMMON+d.FIELDS[letter]
        r = dict(run=m["run"],job=m["job"])
        r.update({k:refs[letter]["native" if k=="pairs" and letter=="d" else k] for k in fields})
        if letter=="c":
            r["pairs"] = fake(m["job"])
        raw.append(r)
    results = d.outcomes(rows,raw,refs)
    unique = [(r["configuration"],r["field"],r["distinct"],r["matching"]) for r in results
              if r["matching"]!=4 or r["distinct"]!=1]
    assert unique==[("OrthoFinder-Phy","pairs",4,0)]
    del raw[3]["pair_set"]
    with pytest.raises(ValueError):
        d.outcomes(rows,raw,refs)


def test_block_pairing_not_ratio_of_medians():
    _,rows = study()
    for row in rows:
        i = "ABCD".index(row["block"])
        if row["method"]=="new-seq":
            row["wall_s"] = str([1,3,2,4][i])
        elif row["method"]=="of-phy":
            row["wall_s"] = str([5,6,2,1][i])
    estimates,contrasts = d.summaries(rows)
    assert len(estimates)==32 and len(contrasts)==15
    r, = [c for c in contrasts if c["metric"]=="wall_s" and c["numerator"]=="OrthoFinder-Phy"
          and c["denominator"]=="OrthoHMM2-Seq"]
    assert [r[k] for k in "ABCD"]==[5.,2.,1.,0.25]
    assert r["median"]==1.5 and r["mad"]==0.875
    assert (r["above_one"],r["equal"],r["below_one"])==(2,1,1)
    assert (r["minimum"],r["maximum"])==(0.25,5.)


@pytest.mark.parametrize("values",([1,2,3],[1,2,3,4,5],[1,2,3,float("inf")]))
def test_no_cherry_picking(values):
    with pytest.raises(ValueError):
        d.describe(values)
