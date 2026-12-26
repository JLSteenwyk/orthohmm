from complete_yeast import passed,design


def test_block_yeast_until_all_gates_are_verified():
    data = [dict(experiment=design.CHOICE,eligible="True",metric=m,condition=c,seeds=10,delta=0.,
                 bridge_cases=1,split_cases=int(c=="turnover"))
            for c in (*design.generator.CONDITIONS,"both") for m in ("precision","recall","f1")]
    assert passed(data)
    assert not passed(data[:-1])
    data[0]["delta"] = -1e-9
    assert not passed(data)
    data[0].update(delta=.003,eligible="False")
    assert not passed(data)
