import pytest
from tree_bench import matched,membership,PARENT


def test_only_satellite_inputs_cross_processes():
    calls=dict(source_genes=["x"],target_genes=["y","z"])
    assert membership([dict(**calls,margin=float("inf"))])==[calls]


def balanced():
    return [dict(scope="base",build=PARENT if i==0 else "test",block=b,position=(b+i)%2,
             n=24,largest=101,cpu_s=(10-i*3),wall_s=10,rss_kib=100,sha="abc")
             for b in range(4) for i in range(2)]


def test_pairs_and_directions():
    cpu,wall,mem=matched(balanced())
    assert cpu["median_ratio"]==.7 and cpu["better"]==4
    assert wall["median_ratio"]==mem["median_ratio"]==1
    assert mem["better"]==0


@pytest.mark.parametrize("key,value",[("sha","def"),("block",5),("position",1),("build","test")])
def test_guards(key,value):
    entries=balanced()
    entries[0][key]=value
    with pytest.raises(ValueError):
        list(matched(entries))
