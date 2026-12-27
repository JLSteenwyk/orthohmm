import numpy as np
import pytest

from bridge_panel import anchor
import guide_summary as summary


def test_identical_single_guide():
    frozen = anchor("R138")[summary.PHY]
    points = [dict(rule=summary.LABEL,kind="observed",endpoint=ep,**dict(zip(summary.RATES,frozen[ep])))
              for ep in summary.QFO]
    r, = summary.panel(points,(summary.LABEL,),("observed",),summary.LABEL)
    assert r["mean_rank"]==5 and r["primary"]==r["no_loss"]==1
    assert r["delta_mean"]==r["eligible"]==0
    # Even very large recall gains cannot offset a decline in precision.
    for row in points:
        row.update(precision=.95,recall=1.,f1=2*.95/1.95)
    r, = summary.panel(points,(summary.LABEL,),("observed",),summary.LABEL)
    assert r["effect"]==1 and r["no_loss"]==r["eligible"]==0


def test_block_validation():
    r=dict(blocks=21,changed=12,intact=6,possible=5,blocks_accepted=5,added=9)
    summary.coherent(r)
    for k in ("blocks","changed","intact","possible","blocks_accepted","added"):
        with pytest.raises(ValueError,match="balance"):
            summary.coherent(dict(r,**{k:0}))


def cost(trees, size):
    return dict(trees=trees,genes=trees*size,residues=trees*size*100,possible_pairs=trees*size*(size-1)//2,
                largest=size,longest=size*100,oversize=trees if size>10 else 0,
                oversize_residues=trees*size*100 if size>10 else 0)


def test_pooling():
    one = dict(anchor=cost(10,10),donor=cost(20,16),additional=cost(5,16),
               intact=cost(4,12),screened=cost(1,12))
    two = dict(anchor=cost(8,10),donor=cost(19,8),additional=cost(0,0),
               intact=cost(0,0),screened=cost(0,0))
    out = list(summary.workloads([one,two],"stress51",2))
    assert out[0]["trees"]==18 and out[1]["largest"]==16
    assert np.isclose(out[1]["genes_per_anchor"],(20*16+19*8)/180)
    assert out[-1]["residues_per_additional"]==.15
    assert out[-1]["trees_per_additional"]==.2
    assert out[-1]["oversize"]==1
    assert list(summary.workloads([two],"stress51",1))[-1]["trees_per_additional"] is None
    with pytest.raises(ValueError,match="Incomplete"):
        list(summary.workloads([one],"stress50",2))
    with pytest.raises(ValueError,match="Missing"):
        list(summary.workloads([one],"qfo",1))
    for bad in (cost(5,12),cost(1,14),dict(cost(1,12),oversize=0)):
        with pytest.raises(ValueError,match="workload"):
            list(summary.workloads([dict(one,screened=bad)],"stress51",1))
    full = dict(one,archival=cost(3,15),bridge=cost(3,14))
    assert len(list(summary.workloads([full],"qfo",1)))==7
    full.update(bridge=cost(6,12))
    with pytest.raises(ValueError,match="Non-nested"):
        list(summary.workloads([full],"qfo",1))
