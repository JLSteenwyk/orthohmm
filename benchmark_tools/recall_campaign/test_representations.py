import pytest
import representations as packing


def sample():
    return {"n1":[("b","A"),("a","VAG")],"n2":[("f","VV"),("k","S"),("g","QL")]}


@pytest.mark.parametrize("kind",packing.KINDS)
def test_change_one_at_a_time_and_validate_full_file(tmp_path,kind):
    x = sample()
    path = packing.prepare(x,tmp_path,kind)
    mapping = packing.sim.read(tmp_path/"map.json")
    labels = packing.check(x,path,kind,mapping)
    assert len(labels)==5
    assert (set(labels)==set("bafkg"))==(kind!="genes")
    assert (set(labels.values())=={"n1","n2"})==(kind!="taxa")
    first, = [p for p in path.iterdir() if p.stem==mapping["taxa"]["n1"]]
    first.write_bytes(first.read_bytes().replace(b"VAG",b"VAD"))
    with pytest.raises(ValueError,match="sequence"):
        packing.check(x,path,kind,mapping)


def test_guard_duplicate_and_map(tmp_path):
    path = packing.prepare(sample(),tmp_path,"taxa")
    with pytest.raises(ValueError,match="renaming"):
        packing.check(sample(),path,"genes",packing.sim.read(tmp_path/"map.json"))
    file = next(path.iterdir())
    file.write_bytes(file.read_bytes()*2)
    with pytest.raises(ValueError,match="ambiguous"):
        packing.load(path)


def test_collision(monkeypatch):
    monkeypatch.setattr(packing,"token",lambda kind,key:"G")
    with pytest.raises(ValueError,match="one-to-one"):
        packing.mapping(sample(),"genes")
