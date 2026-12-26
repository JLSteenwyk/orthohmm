import collections
from timing_design import design, SIZES


def test_counterbalance_and_timing_replication():
    plan = design()
    assert len(set(r["run"] for r in plan)) == len(plan) == 36
    assert len([r for r in plan if not r["optional_control"]]) == 24
    assert set((r["cores"],r["memory_gib"]) for r in plan) == {(32,128)}
    for label in "ABC":
        selected = [r for r in plan if r["block"] == label]
        assert collections.Counter(r["arm"] for r in selected[::2]) == {"candidate":3, "control":3}
        assert len(set((r["dataset"],r["mode"],r["arm"]) for r in selected)) == 12
        for i, j in zip(selected[::2], selected[1::2]):
            assert (i["dataset"],i["mode"]) == (j["dataset"],j["mode"])
    for dataset in SIZES:
        assert len({(r["position"]-1)//4 for r in plan if r["dataset"] == dataset}) == 3
        for mode in ("seq","phy"):
            assert len({r["position"]%2 for r in plan if r["dataset"] == dataset
                        and r["mode"] == mode and r["arm"] == "candidate"}) == 2
