import pytest

from common import digest, write
from direct_receipts import inventory, small_run


def fixtures(root):
    data, receipts = [],{}
    for i,mode in enumerate(("seq","phy")):
        name = "R962-ob4-"+mode
        f = root/name
        f.mkdir()
        identity = dict(dataset="ob4",mode=mode,job="107")
        write(f/"manifest.json",dict(**identity,runner="monitor",freeze_sha="build",
              recovery=True,pilot=False,launch_time=7*i,cpus=list(range(32)),memory_limit=128*2**30))
        for path in ("metrics.json","native.log","samples.jsonl","validation.json"):
            write(f/path,{})
        measures = dict(cpu_s=8,wall_s=4,task_memory_peak_bytes=10000)
        samples = digest(f/"samples.jsonl")
        write(f/"resources.json",dict(**measures,exit=0,affinity_violations=0,oom_kills=0,
                                       samples_sha256=samples))
        write(f/"verified.json",dict(**identity,files={p.name:digest(p) for p in f.iterdir()}))
        receipts[name] = digest(f/"verified.json")
        data.append(dict(**identity,run=name,samples=samples,receipt=receipts[name],
                         **{k:str(v) for k,v in measures.items()}))
    write(root/"products.tsv",{})
    ticket = dict(dataset="ob4",job="107",build="build",source="source",driver="monitor",runs=receipts,
                  files={"products.tsv":digest(root/"products.tsv")})
    return ticket,data


def test_guard_is_one_job(tmp_path):
    doc,rows = fixtures(tmp_path)
    def check(ticket,output):
        inventory(tmp_path,ticket,output,"build","source","monitor")
    check(doc,rows)
    for change in [dict(job="23"),dict(source="other"),dict(build="marker"),dict(runs={})]:
        with pytest.raises(ValueError):
            check(dict(doc,**change),rows)
    for altered in (rows[:1],rows[::-1],rows+[rows[0]],[rows[0],dict(rows[1],cpu_s="1")]):
        with pytest.raises(ValueError):
            check(doc,altered)
    (tmp_path/"R962-ob4-phy"/"native.log").write_text("different")
    with pytest.raises(ValueError):
        check(doc,rows)


@pytest.mark.parametrize("tamper",["manifest","samples","extra","plan","exit","job","method","name","cores"])
def test_bind_direct_receipt(tmp_path,tamper):
    f = tmp_path/"R1009-a2"
    f.mkdir()
    for file in ("native.log","samples.jsonl","validation.json","clocks.json"):
        write(f/file,{})
    write(f/"manifest.json",dict(job="1",method="of-seq"))
    write(f/"resources.json",dict(exit=int(tamper=="exit"),samples_sha256=digest(f/"samples.jsonl")))
    proof = dict(run=f.name,job="2" if tamper=="job" else "1",cores=32,method="of-seq",plan="hash",
                 files={p.name:digest(p) for p in f.iterdir()})
    write(f/"direct.json",proof)
    planned = dict(run=f.name,cores="32",method="of-seq")
    if tamper not in ("exit","job"):
        assert small_run(f,planned,"hash")==dict(run=f.name,job="1",exit=0,source=digest(f/"direct.json"))
    if tamper in ("manifest","samples","extra"):
        (f/{"manifest":"manifest.json","samples":"samples.jsonl","extra":"unexpected"}[tamper]).write_text("x")
    if tamper in ("name","method","cores"):
        planned["run" if tamper=="name" else tamper] = "different"
    with pytest.raises(ValueError):
        small_run(f,planned,"not the hash" if tamper=="plan" else "hash")
