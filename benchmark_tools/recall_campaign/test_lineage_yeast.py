from lineage_yeast import eligible


def test_no_yeast_before_all_prior_checks():
    row = dict(qualified="True",eligible="True",pairs=4,active=2,minimum=0,needs_review="False")
    items = [dict(row,taxa=n) for n in (18,52)]
    assert eligible(items,{18,52})
    assert not eligible(items,{18,52,20})
    assert not eligible(items*2,{18,52})
    for k,v in dict(qualified="False",pairs=3,active=1,minimum=-1.e-8,needs_review="True").items():
        assert not eligible([items[0],dict(items[1],**{k:v})],{18,52})
