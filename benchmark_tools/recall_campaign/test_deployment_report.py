import pytest
from deployment_report import chronological


def test_registered_launches():
    plan = [dict(run=k,dataset="ob",mode="seq",arm="candidate",cpus="32",
                 memory_gib="128",receipt="release01.json") for k in ("A","B")]
    arms = [dict(p,job=str(k),launch_time=str(k*8),wall_s="8",receipt="executed",
                 pilot="False",recovery="True") for k,p in enumerate(plan)]
    chronological(plan,arms)
    for problem in (dict(job="0"),dict(mode="phy"),dict(pilot="True"),dict(launch_time="7"),
                    dict(wall_s="nan"),dict(recovery="False")):
        with pytest.raises(ValueError):
            chronological(plan,[arms[0],dict(arms[1],**problem)])
    with pytest.raises(ValueError):
        chronological(plan,arms[::-1])
