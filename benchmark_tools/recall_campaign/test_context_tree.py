import json

import pytest
import numpy as np

from context_tree import roster
from context_scope import strata


def test_context_holdout_complement():
    blocks = np.repeat(np.arange(10, dtype=np.int32), [9,5,7,3,9,101,210,210,800,1001])
    ids = np.arange(len(blocks))
    context = dict(block=blocks, **strata(blocks,ids,ids%2,ids,ids,ids+1,bins=2))
    idx, pilot = roster(context, "pilot")
    extra, rest = roster(context, "rest")
    assert len(idx) == 4
    assert json.loads(json.dumps(idx+extra)) == idx+extra
    assert not set(idx) & set(extra)
    assert sorted(idx+extra) == list(range(9))
    assert sorted(i for block,_ in pilot+rest for i in block) == ids[blocks < 9].tolist()
    with pytest.raises(ValueError):
        roster(context, "partial")
    context["size"][idx[0]] += 1
    with pytest.raises(ValueError):
        roster(context, "pilot")
