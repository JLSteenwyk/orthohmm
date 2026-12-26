import pytest
import complete_panel as study


def test_preconditions_and_policy_isolation():
    real = [dict(advance="True",experiment=study.CHOICE,split_lost_tp="0")]
    panel = [dict(experiment=study.CHOICE,condition=c,splits=i,joins=1,d_precision=0,
                  d_recall=0,d_f1=.002,qualified="True",complete="10")
             for i,c in enumerate(study.generator.CONDITIONS)]
    assert study.eligible(real,panel)
    assert not study.eligible(real,panel[:1])
    panel[1]["splits"] = 0
    assert not study.eligible(real,panel)
    panel[1].update(splits=2,d_precision=-1e-12)
    assert not study.eligible(real,panel)
    with study.study():
        assert "complete" not in str(study.ROOT)
        assert len(study.generator.design(40)[1])==10
        with pytest.raises(ValueError):
            study.generator.design(32)
    assert set(study.generator.SIZES)=={32,64}
