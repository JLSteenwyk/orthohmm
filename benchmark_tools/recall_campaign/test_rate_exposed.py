from rate_exposed import resolve


def test_combined_veto_must_protect_both_ablation_arms():
    base=dict(experiment="X:both_fast_1.5",d_mean=.003,min_P=0.,min_R=0.,min_F=0.,
              advance=True,point="True",selected=False)
    parts=[dict(base,experiment=k,advance=False) for k in ("retained:fast_1.5","X:new_fast_1.5")]
    assert resolve(parts+[base.copy()])[0]["selected"]
    assert not resolve([parts[0],dict(parts[1],min_P=-1e-7),base.copy()])
