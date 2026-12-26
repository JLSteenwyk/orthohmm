from copy_panel import P,W,adjust,TAXA,SEEDS


def test_shattering_regime_and_uncoupled_site_scale():
    d = {"T":{}, "G":{}, "S":{"SCALING":"0.8"}}
    assert adjust(d)["S"]=={"SCALING":"0.8"}
    assert int(d["T"]["TOTAL_LINEAGES"])==TAXA==52
    assert d["G"]==dict(DUPLICATION="f:20",LOSS="f:16")
    assert len(set(SEEDS))==10 and min(SEEDS)>73261910
    assert W=="global_ok_H_paired" and P=="either_seq_disjoint_margin"
