from pathlib import Path
import sys
import pytest
from guide_calls import adapt,lock,SHARDS
from common import REC


def test_wrapper_is_estimation_only():
    argv = [sys.executable,"-m","orthohmm","a","-o","b","--species_tree_mode","infer"]
    call = adapt(lambda:argv,Path("g"),"sha")
    assert call()[4]=="sha" and call()[5:]==argv[3:]
    argv.append("--species_tree")
    with pytest.raises(ValueError):
        call()


@pytest.mark.skipif(not (REC/"results/R359-p0/verified.json").exists(),
                    reason="requires the archived R359 guide receipts")
def test_all_failures_admitted_for_guide_only():
    active = lock()
    batches = [active[i::SHARDS] for i in range(SHARDS)]
    names = [r["case"] for batch in batches for r,path in batch]
    assert len(names)==len(set(names))==35 and min(map(len,batches))==4
