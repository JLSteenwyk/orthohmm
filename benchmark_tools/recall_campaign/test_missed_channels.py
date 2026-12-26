import numpy as np
from missed_channels import access,summarize


def test_missed_channels_representative_not_offered_to_existing_taxon():
    sp = np.array([0,1,1,2])
    seq = np.array([0,0,1,2])
    rep = np.array([True,False,False,False])
    assert access(np.array([0,3,1]),np.array([2,0,3]),sp,seq,rep).tolist()==[False,True,False]


def test_missed_channels_direct_can_be_later_and_inherited_is_not_gained_twice():
    a = np.array([True,False,False])
    b = np.array([False,True,False])
    z = dict(primary=a,R053=a,R061=b,R185=b,R230=~(a|b),direct_primary=a&b,
             direct_R053=a,direct_R061=b,direct_R185=b,
             of=b,edge=np.arange(3),length_ratio=np.ones(3))
    z.update(dict.fromkeys(["shared","four","shortlist","selected","offered","intact","single","both"],a))
    entire = list(summarize([("test","any",z)]))
    assert [r["evidence_added"] for r in entire[:5]]==[1,0,1,0,1]
    assert [r["gene_direct"] for r in entire[:5]]==[0,1,2,2,2]
    assert [r["unsupported"] for r in entire[5:10]]==[1,1,0,0,0]
    assert all(r["unsupported"]+r["gene_direct"]+r["indirect"]==r["denominator"] for r in entire)


def test_missed_channel_command_dispatches_bound_partition(tmp_path,monkeypatch):
    from unittest.mock import create_autospec
    import missed_channels as m
    arm = dict(groups=np.array([2,2,3]))
    inspector = create_autospec(m.inspected,return_value=[("a","b",{})])
    monkeypatch.setattr(m.compare,"validate",lambda:None)
    monkeypatch.setattr(m.compare,"Dataset",lambda name:name)
    monkeypatch.setattr(m.compare,"Input",lambda name:"case")
    monkeypatch.setattr(m.compare,"native",lambda d:np.array([1]))
    monkeypatch.setattr(m,"cache",lambda d,r,n:arm)
    monkeypatch.setattr(m,"inspected",inspector)
    monkeypatch.setattr(m,"channels",lambda d,g,items,clock:None)
    monkeypatch.setattr(m,"summarize",lambda items:[dict(result="complete")])
    monkeypatch.setenv("SLURM_JOB_ID","1")
    m.run("qfo",tmp_path/"result")
    assert inspector.call_count==1
    assert inspector.call_args.args[3].tolist()==[0,0,1]
    assert m.read(tmp_path/"result"/"verified.json")["dataset"]=="qfo"
