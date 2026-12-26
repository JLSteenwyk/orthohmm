import pytest
from confirmation_ledger import matches,verify_counts,verify_stages


def test_missing_membership_diagnostic_is_not_a_pairwise_zero():
    assert matches("NA","NA") and matches("23","23.0")
    assert not matches("NA","0") and not matches("0","NA")


def test_independent_singletons_and_checkpoint_exclusion():
    counts=dict(genes=3,orthogroups=2,singletons=0,phylogeny_root_hogs=2,phylogeny_checkpoint_hits=0,
                phylogeny_remapped_checkpoint_hits=0,phylogeny_species_tree_checkpoint_hit=False)
    observed=dict(genes=3,orthogroups=2,singletons=1)
    cards=[dict(mode="phy",groups=2,singletons=1)]
    verify_counts(counts,observed,cards,"phy")
    with pytest.raises(ValueError,match="membership"):
        verify_counts(counts,dict(observed,singletons=0),cards,"phy")
    with pytest.raises(ValueError,match="Reused"):
        verify_counts(dict(counts,phylogeny_checkpoint_hits=1),observed,cards,"phy")


def test_stage_recheck():
    stage=dict(wall_s=2,user_cpu_s=2,system_cpu_s=1,peak_process_tree_rss_bytes=100)
    metrics={"stages":{"search":stage}}
    items=list(verify_stages(metrics,{"stages_wall_s":{"search":2}}))
    assert items[0]["cpu_s"]==3
    with pytest.raises(ValueError,match="accounting"):
        list(verify_stages(metrics,{"stages_wall_s":{"search":3}}))
