from types import SimpleNamespace
import pytest
from order_experiment import instrument,verify_calls
import width_trial as probe


def test_only_primary_setting_changed(monkeypatch):
    seen=[]
    def run(x,y,**options):
        seen.append(options)
        return SimpleNamespace(candidate_count=3)
    monkeypatch.setattr(probe,"original",run)
    q=SimpleNamespace(species_file="query")
    probe.trial(q,q,band_width=64,kmer_k=4)
    assert seen==[dict(band_width=192,kmer_k=4)]
    with pytest.raises(ValueError):
        probe.trial(q,q,band_width=192)
    assert instrument(lambda _:["py","-m","orthohmm","inputs"],"wrapper","seq")==["py","wrapper","inputs"]


def test_require_exact_species_inventory(tmp_path):
    inputs=tmp_path/"input"
    inputs.mkdir()
    (inputs/"s").touch()
    (tmp_path/"native.log").write_text("PROBE_PAIR s s 3 2\n")
    assert verify_calls(tmp_path,1)==dict(candidates=3,rerouted=2)
    with pytest.raises(ValueError):
        verify_calls(tmp_path,2)
