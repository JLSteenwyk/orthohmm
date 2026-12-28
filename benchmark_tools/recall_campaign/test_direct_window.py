"""Scheduling, software manifest and resource checks for direct timings."""
from copy import deepcopy

import pytest

import direct_window as w


def test_williams_sequence():
    plan = list(w.design())
    w.balanced(plan)
    assert len(set(v["run"] for v in plan))==16
    names = {"new-seq":"a","of-seq":"b","of-phy":"c","new-phy":"d"}
    assert "".join(names[v["method"]] for v in plan)=="abdcbcadcdbadacb"
    assert {v["cores"] for v in plan}=={32}
    assert len({v["freeze"] for v in plan})==2
    with pytest.raises(ValueError):
        w.balanced(plan[:-1])
    swapped = [r for i in range(4) for r in (plan[4*i],plan[4*i+1],plan[4*i+3],plan[4*i+2])]
    with pytest.raises(ValueError,match="predecessor"):
        w.balanced(swapped)


def test_plan_hash_does_not_replace_design_check(monkeypatch,tmp_path):
    base = {"inputs":{"4":{"one":"a"}}}
    plan = w.locked(base)
    path = tmp_path/"timing.tsv"
    monkeypatch.setattr(w,"PLAN",path)
    w.table(path,plan)
    old = w.digest(path)
    assert w.schedule(old,base)==plan
    plan[0]["cores"] = 1
    w.table(path,plan)
    for sha in [old,w.digest(path)]:
        with pytest.raises(ValueError):
            w.schedule(sha,base)


def test_of_command_and_input_checks(monkeypatch,tmp_path):
    base = dict(inputs={"4":{"input":"sha"}},identity={"files":{"tool":"z"},"builds":{"of":{"src":"a"}}},
                spec={"of":str(tmp_path),"famsa":None})
    manifest = dict(method="of-phy",cpus=list(range(32)),host="bizon",memory_limit=2**37,
                    inputs=base["inputs"]["4"],size=4,diagnostic=False,package="of",runner=w.MONITOR,
                    tools={str(tmp_path/"bin/orthofinder"):"z"},environment={"key":"val"},gene_strategy="auto",
                    command=w.paired.panel.command_for("of-phy",tmp_path.resolve(),tmp_path/"bin/orthofinder","mafft"),
                    code={"src":"a"})
    base["identity"]["files"].update(manifest["tools"])
    r = dict(method="of-phy",input_sha=w.checksum(manifest["inputs"]))
    monkeypatch.setattr(w,"read",lambda _:manifest)
    w.settings(tmp_path,manifest,r,base)
    for key,value in (("cpus",[0]*32),("inputs",{}),("package","old"),
                      ("command",manifest["command"]+["-og"]),("size",8),
                      ("runner","other"),("method","of-seq"),("diagnostic",True),
                      ("code",{"src":"b"}),("environment",{"key":"different"})):
        with pytest.raises(ValueError):
            w.settings(tmp_path,{**manifest,key:value},r,base)


def test_reject_bad_monitor(monkeypatch,tmp_path):
    cost = dict(exit=0,oom_kills=0,affinity_violations=0,wall_s=12.,cpu_s=164.,
                utilization=.42,other_busy_cores=79.,busy_siblings=23.,
                task_memory_peak_bytes=12,peak_anon_bytes=10,peak_rss_bytes=11)
    raw = {"manifest.json":{},"resources.json":deepcopy(cost),"validation.json":{"genes":73266,"groups":123}}
    monkeypatch.setattr(w,"read",lambda x:raw[x.name])
    monkeypatch.setattr(w,"settings",lambda *args:None)
    for fn in ("recheck_resources","check_timing_settings"):
        monkeypatch.setattr(w.paired.panel,fn,lambda *args:None)
    assert w.eligibility(tmp_path,{},None)[1]==cost
    for key,value in cost.items():
        new = float("nan") if key in ("utilization","other_busy_cores","busy_siblings") else int(not value)
        raw["resources.json"] = {**cost,key:new}
        with pytest.raises(ValueError):
            w.eligibility(tmp_path,{},None)
