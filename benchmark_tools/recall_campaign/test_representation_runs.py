from pathlib import Path

import pytest
import representation_runs as runs


@pytest.mark.parametrize("n",[1,4])
@pytest.mark.parametrize("mode",["seq","phy"])
@pytest.mark.parametrize("arm",["control","recovery"])
def test_resource_and_stage_receipt(n,mode,arm):
    meta = dict(cpu_budget=n,search_workers=1,search_total_threads=n,search_threads_per_worker=n,
                search_result_order="canonical",family_recovery=arm=="recovery")
    stages = dict(phylogeny={}) if mode=="phy" else {}
    if arm=="recovery":
        stages.update(missing_taxon_search={},family_recovery={})
    else:
        meta.pop("family_recovery")
    data = dict(status="complete",stages=stages,metadata=meta)
    runs.metrics(data,mode,arm,n)
    with pytest.raises(ValueError):
        runs.metrics(data,mode,"control" if arm=="recovery" else "recovery",n)
    if n==1:
        meta["search_threads_per_worker"] = 4
    else:
        meta["search_workers"] = 2
    with pytest.raises(ValueError):
        runs.metrics(data,mode,arm,n)


def test_different_outputs_for_each_trial():
    paths = {runs.path(Path("root"),dict(condition="c",seed=1,kind=k),mode,arm)
             for mode in runs.src.MODES for arm in runs.src.ARMS for k in runs.rep.KINDS}
    assert len(paths)==20
