import itertools

import numpy as np
import pytest

import split_limit as lim
import split_certificate as alt
from scores import flatten


def test_every_mask_and_matched_support():
    order = list(itertools.product(["observed", *alt.POLICIES], ["base", "full"]))
    for k in range(256):
        present = [item for j, item in enumerate(order) if k & (1 << j)]
        channel = lim.channel(k)
        other = alt.support(present)
        if isinstance(channel, str):
            assert other == {"outside": "others", "anchor": "existing", "miss": "absent"}[channel]
        else:
            paired, pattern = channel
            assert other == (tuple(p for j, p in enumerate(alt.POLICIES) if pattern & (1 << j)), paired)
    assert lim.channel(4 + 32) == (False, 2)  # Base only in a different policy.
    assert lim.channel(12 + 32) == (True, 3)
    assert lim.channel(2 + 128) == "anchor"


def test_matrix_rules_cover_all_subsets():
    d = lim.selection()
    assert d.shape == (16384, 14)
    assert list(d[0]) == [0] * 14 and list(d[-1]) == [1] * 14
    assert len(np.unique(d, axis=0)) == 16384
    for name, i in lim.fixed():
        for (supported, bits), v in zip(lim.CHANNELS, d[i]):
            ok = (name != "anchor" and bits.bit_count() >= int(name[-1])
                  and (not name.startswith("matched") or supported))
            assert bool(v) == ok


def test_macro_not_pooled():
    from types import SimpleNamespace
    rng = np.random.default_rng(334)
    for ep, count in lim.N.items():
        ref = SimpleNamespace(macro=ep != "VGNC", name=ep)
        raw = rng.integers(1, 100, (18, count, 2))
        total = rng.integers(100, 200, count)
        grid = lim.rates(ep, raw, total)
        for i, a in enumerate(raw):
            expected = flatten(ref, np.column_stack([a, total-a[:, 0]]))
            assert list(grid[i]) == list(expected)
            assert alt.metrics(ep, [(int(t), int(f), int(n)) for (t, f), n in zip(a, total)]) == expected
        with pytest.raises(ValueError):
            lim.rates(ep, raw, np.zeros(count, np.int64))


def test_all_effects_from_synthetic_cells(monkeypatch):
    # Include empty decisions, distinct decisions giving identical scores, and losses in P despite higher F1.
    rng = np.random.default_rng(41647)
    order = list(itertools.product(["observed", *alt.POLICIES], ["base", "full"]))
    masks = [1, 2, 4, 8, 12, 17, 32, 48, 52, 68, 117, 127, 128, 129, 192, 255]
    data = {
        "R909_design": [dict(policy=p, stage=s, bit=str(2**j)) for j, (p, s) in enumerate(order)],
        "R910_masks": [dict(mask=str(k), pairs=str(1000+k)) for k in masks],
        "R910_units": [],
        "R816_scores": [],
    }
    methods = [{"configuration": lim.PHY}]
    for i in range(9):
        methods.append({"configuration": "competitor" + str(i)})
    for ep in [*lim.OTHER, *lim.QFO]:
        if ep in lim.OTHER:
            f1 = .75
        else:
            units = lim.N[ep]
            base = np.zeros((units, 2), dtype=np.int64)
            total = np.zeros(units, dtype=np.int64)
            for k in [0, *masks]:
                for j in range(units):
                    t, f = int(rng.integers(2, 14)), int(rng.integers(0, 4))
                    if not k or k == 8:
                        f = 0
                    if k & 2:
                        base[j] += t, f
                    total[j] += t
                    data["R910_units"].append(dict(mask=str(k), unit=str(j), endpoint=ep, tp=str(t), fp=str(f)))
            t, f = base.sum(axis=0)
            p, r, f1 = lim.rates(ep, base[None], total)[0]
            data["R816_scores"].append(dict(policy="observed", stage="full", endpoint=ep,
                tp=str(t), fp=str(f), fn=str(total.sum()-t), precision=str(p), recall=str(r), f1=str(f1)))
        methods[0][ep+"_F1"] = str(f1)
        rivals = [i / 12 for i in range(1, 10)]
        methods[0][ep+"_rank"] = str(1 + sum(r > f1 for r in rivals) + .5*rivals.count(f1))
        for method, peer in zip(methods[1:], rivals):
            method[ep+"_F1"] = str(peer)
    for method in methods:
        method["panel"] = "recovery"
        for suffix in ("_F1", "_rank"):
            values = [float(v) for k,v in method.items() if k.endswith(suffix)]
            if values:
                method["mean"+suffix] = str(sum(values)/5)
    data["R493_methods"] = methods

    def rows(name, **params):
        return [x for x in data[name] if all(x[k] == v for k, v in params.items())]

    def capture(path, table):
        data[path.stem] = [{k: "NA" if v is None else str(v) for k, v in r.items()} for r in table]

    for module in (lim, alt):
        monkeypatch.setattr(module, "records", rows)
        monkeypatch.setattr(module, "table", capture)
    lim.run()
    alt.run()
    assert len(data["R912_checks"]) == 11
    a, b = data["R911_limits"]
    assert 1 < int(b["rules"]) < int(a["rules"]) == 16384
    assert int(a["profiles"]) < int(a["rules"])
    assert len(data["R911_endpoints"]) == 27
    data["R911_limits"][1]["profiles"] = "999999"
    with pytest.raises(ValueError, match="profiles"):
        alt.run()
