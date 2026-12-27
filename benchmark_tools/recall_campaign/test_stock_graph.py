import numpy as np
import pytest

import stock_graph as replay
from stock_worker import partition,SavedHits


def test_stock_partition_tracks_order():
    assert partition([[0,1],[2]],3)!=partition([[2],[0,1]],3)
    assert partition([[0,1],[2]],3)==partition([[1,0],[2]],3)
    for groups in ([[1],[1,0]],[[1,2]],[[1,2],[],[0]]):
        with pytest.raises(ValueError):
            partition(groups,3)


def test_bridge_requires_canonical_order():
    s = object.__new__(SavedHits)
    s.names = ["p","q"]
    s.hits = [np.arange(3)]*3
    s.collections = 0
    s.metadata = dict(evalue_threshold=.001)
    assert s.collect(s,.001,{"p":0,"q":1},result_order="canonical")==tuple(s.hits)
    for ix,order in (([0,1],"arrival"),([1,0],"canonical")):
        with pytest.raises(ValueError):
            s.collect(s,.001,dict(zip(s.names,ix)),result_order=order)


def test_only_raw_reuse():
    old = dict(singletons=0,genes=27,phylogeny_checkpoint_hits=0,phylogeny_remapped_checkpoint_hits=0,
               phylogeny_species_tree_checkpoint_hit=False,phylogeny_reconciled_families=6)
    data = dict(status="complete",counts=old,metadata=dict(family_recovery=True))
    now = dict(old,singletons=2,phylogeny_checkpoint_hits=6)
    check = lambda a: replay.counters(data,dict(data,counts=a),dict(singletons=2),True)
    assert check(now)==now
    for change in (dict(genes=28),dict(singletons=1),dict(phylogeny_checkpoint_hits=0),
                   dict(phylogeny_species_tree_checkpoint_hit=True),dict(phylogeny_remapped_checkpoint_hits=1)):
        with pytest.raises(ValueError):
            check(dict(now,**change))


def test_inventory_and_isolated_pilot_order():
    rows = [dict(phase=k) for k in ("initial","multipass","profile","pre_refine")]
    assert len(replay.stages(rows,"ob4"))==4
    with pytest.raises(ValueError):
        replay.stages(rows[::-1],"ob4")


def test_replay_writes_two_mode_receipt(monkeypatch,tmp_path):
    from types import SimpleNamespace
    root = tmp_path/"results"
    root.mkdir()
    replay.write(tmp_path/"verified.json",dict(version=1))
    monkeypatch.setattr(replay.stock,"APP",tmp_path)
    monkeypatch.setattr(replay.stock,"environment",lambda _: {})
    monkeypatch.setattr(replay,"REC",tmp_path)
    monkeypatch.setattr(replay,"task_cpus",lambda:1)
    monkeypatch.setattr(replay.shutil,"disk_usage",lambda _:SimpleNamespace(free=226*1024**3))
    monkeypatch.setenv("SLURM_JOB_ID","55")
    def trial(parent,ds,mode,cores,setup):
        (parent/mode).mkdir()
        replay.write(parent/mode/"observed.json",dict(mode=mode))
        return dict(mode=mode),[dict(phase="one")]
    monkeypatch.setattr(replay,"evaluate",trial)
    replay.run("Rtest-ob4")
    f = root/"Rtest-ob4"
    obj = replay.read(f/"verified.json")
    assert obj["stock"]==replay.digest(tmp_path/"verified.json")
    assert obj["job"]=="55" and set(obj["clock"])=={"seq","phy"}
    assert obj["files"]=={s:replay.digest(f/s) for s in (
        "seq/observed.json","phy/observed.json","layers.tsv","replay.tsv")}
