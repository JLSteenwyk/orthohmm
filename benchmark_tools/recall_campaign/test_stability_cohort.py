import pytest
import stability_cohort as c


def test_comparison_retains_failures():
    data = [dict(a,passed=int(a["builder"]=="stock"),status="verified" if a["builder"]=="stock" else "failed",
                 binary="compiled",source="fixed") for a in c.manifest()]
    both = list(c.paired(data))
    assert len(both)==8 and all(r["delta"]==-1 and not r["both_pass"] for r in both)
    with pytest.raises(ValueError):
        list(c.paired(data[1:]))
    with pytest.raises(ValueError):
        list(c.paired(data[:-1]+[dict(data[-1],source="changed")]))


def test_scalar_uses_all_passes():
    outputs = c.records("R852a_summary")[:2]
    parts = c.records("R852a_steps")[:104]
    c.scalar_match(outputs,parts)
    with pytest.raises(ValueError):
        c.scalar_match(outputs,parts[:-1]+[dict(parts[-1],raw="not the same")])
    with pytest.raises(ValueError):
        c.scalar_match(outputs[:1]+[dict(outputs[1],evalue="not the same")],parts)
