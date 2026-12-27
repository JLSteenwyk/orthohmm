from types import SimpleNamespace
import product_joint as j


def test_matched_error_and_within(monkeypatch):
    panel = SimpleNamespace(sp={1:1,2:1,3:2,4:3},vg={(1,2):"u",(1,3):"v"})
    monkeypatch.setattr(j.p,"cases",lambda _: [("VGNC","VGNC",2,{(1,3)},set())])
    arms = {k:{(1,2):0,(1,3):1} for k in j.ARMS}
    arms["control"][1,4] = 6
    result = list(j.combine(panel,arms,{(1,4)}))
    assert len(result)==3 and not result[0]["cross"]
    assert result[-1]==dict(endpoint="VGNC",unit="VGNC",kind="fp",cross=1,
                            control=6,recovery=0,external=0,count=1)
