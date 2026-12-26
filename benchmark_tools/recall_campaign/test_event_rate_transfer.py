import pytest
from event_rate_transfer import selected,roster


def test_ignore_diagnostic_and_break_ties_lexically():
    def row(label,value,advance=True):
        return dict(experiment=label,mean_F1=value,advance=str(advance))
    data = [row("unfiltered",1.),row("D",1.),row("A",1.),row("joint",1.,False)]
    with pytest.raises(ValueError):
        selected(data)
    assert selected([*data,row("direct",.1),row("band",.1)])=="band"


def test_zero_eligible_parent_is_a_valid_unchanged_observation(tmp_path):
    data = tmp_path/"case"
    data.mkdir()
    (tmp_path/"attempts.tsv").write_text("case\tparents\ncase\t0\n")
    (data/"records.json").write_text("[]")
    assert roster(data)==[]
    (data/"calls.npz").touch()
    with pytest.raises(ValueError):
        roster(data)
    (data/"records.json").write_text("[[1,2]]")
    with pytest.raises(ValueError):
        roster(data)
