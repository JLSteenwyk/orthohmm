from relay_errors import tally


def test_count_origins_separately():
    assert tally([])["worst_product"]==0
    a = tally([dict(tp=1,within=3,between=0),dict(tp=0,within=1,between=4)])
    assert (a["tp"],a["within"],a["between"])==(1,4,4)
    assert (a["bad"],a["pure_error"],a["worst_product"])==(2,1,5)
