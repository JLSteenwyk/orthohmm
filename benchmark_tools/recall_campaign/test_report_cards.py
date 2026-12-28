import pytest

from common import HERE
import portable_audit
import report_cards


def test_report_and_clean_installation_checks():
    report_cards.run()
    portable_audit.simulations()


def test_recall_overview():
    doc = (HERE/"README.md").read_text()
    rows = report_cards.keyed(report_cards.records("BENCHMARK_SUMMARY"),
                             "experiment","mode","benchmark")
    for endpoint in report_cards.ENDPOINTS:
        cells = [endpoint]
        for method in ("OrthoHMM2-Seq", "OrthoHMM2-Phy"):
            cells.append(" to ".join(report_cards.pct(rows[tag, method, endpoint]["recall"])
                                     for tag in ("R002", "R138")))
        cells.append(report_cards.pct(rows["R138", "OrthoFinder-Phy", endpoint]["recall"]))
        assert doc.count("| "+" | ".join(cells)+" |") == 1


@pytest.mark.parametrize("change", ["delete", "duplicate", "close", "edit"])
def test_fails_closed_on_changed_report(change):
    doc = (HERE / "REPORT.md").read_text()
    card = report_cards.render("principal")
    replacement = {"delete": "", "duplicate": card + card, "close": card + "<!-- /principal -->",
                   "edit": card.replace("Seq", "Phy", 1)}[change]
    with pytest.raises(ValueError, match="principal"):
        report_cards.verify(doc.replace(card, replacement))


@pytest.mark.parametrize("field", ["output", "inputs", "calls", "tp", "status", "stock", "mode"])
def test_reject_changed_replay(monkeypatch, field):
    original = portable_audit.rows

    def damaged(path):
        data = list(original(path))
        if path.name == "R726_replay.tsv":
            data[-1][field] = "changed"
        return data

    monkeypatch.setattr(portable_audit, "rows", damaged)
    with pytest.raises(ValueError):
        portable_audit.simulations()


@pytest.mark.parametrize("cells", [["a", "b"], ["a|b"], ["a\nb"]])
def test_escape_tables(cells):
    with pytest.raises(ValueError, match="Unsafe"):
        report_cards.md(["column"], [cells])

@pytest.mark.parametrize("damage", ["paired", "complete", "attempts", "hits", "changed_bytes", "calls"])
def test_representation_control(monkeypatch, damage):
    raw = report_cards.records

    def changed(k, **opts):
        values = list(raw(k, **opts))
        if k=="R784_overview":
            row = next(r for r in values if r["kind"]=="one")
            row[damage] = "1"
        return values

    monkeypatch.setattr(report_cards, "records", changed)
    with pytest.raises(ValueError, match="Incomplete|Repeat"):
        report_cards.representation()

@pytest.mark.parametrize("column,value", [("match","False"), ("cpus","8"), ("proteins","0")])
def test_contradictory_deployment(monkeypatch, column, value):
    data = list(report_cards.records("R977_products"))
    data[0][column] = value
    monkeypatch.setattr(report_cards, "records", lambda name: data)
    with pytest.raises(ValueError, match="Inconsistent verification"):
        report_cards.deployed()

@pytest.mark.parametrize("field", ["A","B","C","median","mad","minimum","maximum"])
def test_reject_changed_startup(monkeypatch, field):
    raw = report_cards.records

    def changed(k, **opts):
        values = list(raw(k, **opts))
        if k=="R978_ratios":
            item = next(r for r in values if r["metric"]=="task_memory_peak_bytes")
            item[field] = str(float(item[field]) + 0.001)
        return values

    monkeypatch.setattr(report_cards, "records", changed)
    with pytest.raises(ValueError, match="startup"):
        report_cards.startup()
