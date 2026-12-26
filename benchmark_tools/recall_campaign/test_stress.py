import pytest

from stress_report import aggregate, ARMS, CONDITIONS
from stress_panel import adjust


def test_marker_status_and_empty_constraint_policy():
    import numpy as np
    from root_events import emitted
    from stress_cli import NO_MARKERS, classify_failure
    from sim_cli import sim
    assert classify_failure(1, NO_MARKERS, sim.failure)["status"] == "no_eligible_markers"
    with pytest.raises(RuntimeError):
        classify_failure(1, NO_MARKERS + "\nValueError: truncated", sim.failure)
    args = np.array([1, 2, 5]), np.array([1, 2, 4]), np.array([1, 1, 2])
    assert emitted(*args, True)[0].tolist() == [1]
    assert emitted(*args, False)[0].tolist() == [1, 2]


def test_only_declared_challenge_parameters_change():
    data = {"T": {"TOTAL_LINEAGES": "8"}, "G": {}, "S": {"SCALING": "0.8"}}
    assert adjust(data) == {"T": {"TOTAL_LINEAGES": "16"},
                            "G": {"DUPLICATION": "f:20", "LOSS": "f:16"},
                            "S": {"SCALING": "0.8"}}


def test_clusters_only_pair_complete_histories():
    attempts = [dict(seed=s, condition=c, status="complete" if (s, c) != (2, CONDITIONS[1]) else "failure")
                for s in (1, 2) for c in CONDITIONS]
    scores = [dict(**r, experiment=arm, precision=.96, recall=.9, f1=.93, d_tp=1, d_fp=0,
                   d_precision=.02 if r["seed"] == 1 else -.01, d_recall=.03, d_f1=.025)
              for r in attempts if r["status"] == "complete" for arm in ARMS]
    report = aggregate(scores, attempts)
    assert len(report) == 18
    full = next(x for x in report if x["metric"] == "precision" and x["condition"] == "both")
    assert (full["delta"], full["seeds"], full["cases"], full["low"]) == (.02, 1, 2, None)
    ordinary = report[0]
    assert ordinary["delta"] == pytest.approx(.005)
    assert ordinary["declines"] == 1
    with pytest.raises(ValueError):
        aggregate(scores[:-1], attempts)
    with pytest.raises(ValueError):
        aggregate(scores + [scores[-1]], attempts)
