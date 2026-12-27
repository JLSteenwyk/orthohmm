"""Only labelled within-pillar pairs count towards transfer accuracy."""
import numpy as np
from tier_report import states
from transfer_channels import bins


def test_reference_subset():
    keys = np.array([1,4,5,13])
    probe = dict(keys=np.array([5,1,4]),positive=np.array([1,0,1],bool))
    code = np.array([(5+1)*3+1,3*3,4*3+2,3*3+1])
    groups = bins(keys,code,probe,"high",np.array([1,1,0],bool))
    old = dict(search="s",predictions=1,cross=0,arm="control")
    new = dict(search="s",predictions=4,cross=3,arm="recovery")
    result = states(groups,old,new)
    assert result["added_tp"]==1 and not result["added_fp"]
    assert result["retained_fp"]==1 and sum(r["unlabelled"] for r in groups)==2
