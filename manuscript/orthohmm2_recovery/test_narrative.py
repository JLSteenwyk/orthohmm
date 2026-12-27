"""The figure environment is not needed for the numerical prose checks."""
import json
from zipfile import ZipFile

import pytest

from narrative import Ledger


def ledger(tmp_path, value):
    (tmp_path / "layout").mkdir()
    (tmp_path / "layout/review.json").write_text(json.dumps([dict(part=10, value=value)]))
    with ZipFile(tmp_path / "Supplementary_Tables.zip", "w") as z:
        z.writestr("Table_S1.tsv", "mode\tprecision\tpairs\nSeq\t0.93027\t1356\nPhy\t0.95000\t238\n")
    return Ledger(tmp_path)


def compare(a, tmp_path):
    r = a.one("S1", mode="Seq")
    a.cite(10, "S1", "pair count", r["pairs"], style="count")
    a.cite(10, "S1", "estimate and change", r["precision"], -.00074)
    a.verify(tmp_path)


def test_math_minus_and_formatting(tmp_path):
    compare(ledger(tmp_path, "1,356 pairs. F1 93.03% (\u22120.07 points)."), tmp_path)


@pytest.mark.parametrize("phrase", [
    "1,355 pairs. F1 93.03% (-0.07 points).",
    "11,356 pairs. F1 93.03% (-0.07 points).",
    "1,356 pairs. F1 93.03% (0.07 points).",
    "1,356 pairs. F1 93.02% (-0.07 points).",
    "1,356 pairs. F1 -0.07% (93.03 points).",
    "1,356 pairs. F1 93.03% (-0.07 points). Other: 93.03.",
])
def test_altered_values(tmp_path, phrase):
    with pytest.raises(ValueError):
        compare(ledger(tmp_path, phrase), tmp_path)


def test_ambiguous_and_unavailable_sources(tmp_path):
    a = ledger(tmp_path, "1,356 pairs.")
    with pytest.raises(ValueError, match="ambiguous"):
        a.one("S1")
    with pytest.raises(ValueError, match="ambiguous"):
        a.one("S1", mode="absent")
    a.cite(10, "S2", "missing source", 1356, style="count")
    with pytest.raises(ValueError, match="source"):
        a.verify(tmp_path)
