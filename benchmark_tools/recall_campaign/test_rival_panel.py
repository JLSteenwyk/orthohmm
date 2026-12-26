import pytest
import rival_panel as panel
from rival_transfer import shard


def test_design_lock():
    panel.lock()
    with panel.study():
        assert max(panel.generator.design(12)[1])<min(panel.generator.design(20)[1])
        with pytest.raises(KeyError):
            panel.generator.design(16)
    assert 16 not in panel.generator.SIZES and 12 not in panel.generator.SIZES


def test_per_stratum_and_contrast():
    values = [dict(stage=s,condition=c,metric=k,delta=0,tp_added=1,seeds=4,experiment=panel.RULE)
              for s in ("stress","stress_combined") for c in (*panel.generator.CONDITIONS,"both")
              for k in ("precision","recall","f1")]
    assert panel.admissible(values)
    assert not panel.admissible(values[:-1])
    values[0]["delta"] = -1e-15
    assert not panel.admissible(values)
    x = [shard(list(range(20)),j) for j in range(4)]
    assert sorted(sum(x,[]))==list(range(20))
    for chunk in x:
        assert len(chunk)==5 and len({r%2 for r in chunk})==2
