"""Clock attribution should not assign a timer to inferred graph connectivity."""
import pytest
import stage_costs as report
from trace_cost import CORE,stages


def test_domains():
    assert report.domain("edge","connected")==("seq","control",())
    assert report.domain("control","initial")[2]==("clustering",)
    assert report.domain("control","profile")[2]==("profile_expansion",)
    assert report.domain("recovery","seq_recovery")==("seq","recovery",report.EXTRA)
    assert report.domain("recovery","phy_recovery")==("phy","recovery",report.EXTRA)
    assert report.domain("best","reciprocal")==("seq","control",("network_edges",))
    with pytest.raises(ValueError):
        report.domain("unknown","phase")


def test_stage_census():
    stage = dict(wall_s=1,user_cpu_s=.25,system_cpu_s=.75,peak_process_tree_rss_bytes=20)
    base = dict(stage,status="complete",stages={k:stage for k in CORE},metadata={},
                wall_s=10,user_cpu_s=10)
    assert len(stages(base,"seq","control"))==len(CORE)
    with pytest.raises(ValueError):
        stages(dict(base,wall_s=2),"seq","control")
    with pytest.raises(ValueError):
        stages(base,"seq","recovery")
