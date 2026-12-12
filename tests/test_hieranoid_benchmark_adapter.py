from hashlib import sha256
from io import StringIO
from subprocess import CompletedProcess

import pytest

from benchmark_tools.audit_hieranoid_assignments import audit
from benchmark_tools.hieranoid_benchmark_outputs import convert, group_rows
from benchmark_tools import hieranoid_long_alignment
from benchmark_tools.resume_hieranoid_benchmark import plan
from benchmark_tools.stage_hieranoid_benchmark import search_workers, stage


@pytest.fixture
def sql_hierarchy(tmp_path):
    (tmp_path / "guide.nwk").write_text("((A,B)Node1,C)Root;\n")
    (tmp_path / "protein_ids.tsv").write_text(
        "staged_id\tspecies\toriginal_id\nH1\tA\tsp|a|1\nH2\tB\tb\nH3\tC\tc\nH4\tA\td\n")
    for node, groups, entries in [
        ("Node1", "N:H1,H2", [("A", "H1"), ("B", "H2")]),
        ("Root", "R:N,H4,H3", [("C", "H3"), ("Node1", "N"), ("Node1", "H4")]),
    ]:
        directory = tmp_path / "native/mkad/nodes" / node
        directory.mkdir(parents=True)
        (directory / f"{node}.expandedGroups.txt").write_text(groups + "\n")
        (directory / f"sqltable.{node}").write_text("".join(
            f"{groups[0]}\t100\t{name}.fa\t1.000\t{token}\n" for name, token in entries))
    return tmp_path


def test_sql_audit_reconstructs_alias_and_carried_protein(sql_hierarchy):
    raw = sql_hierarchy / "native.tsv"
    raw.write_text("a\tb\nc\td\nb\tc\na\tc\n")
    result = audit(sql_hierarchy, raw)
    assert result["nodes"] == 2 and result["sql_rows"] == 5
    assert result["descendant_aliases"] == 1 and result["raw_pairs_verified"] == 4
    assert audit(sql_hierarchy)["raw_pairs_verified"] is None


@pytest.mark.parametrize("pairs", [
    "a\tb\na\tc\na\tc\nc\td\n",  # duplicate
    "a\tb\na\tc\nb\tc\n",  # missing
    "a\tb\na\tc\nb\tc\nc\td\na\td\n",  # root clique
])
def test_sql_audit_rejects_wrong_projection(sql_hierarchy, pairs):
    raw = sql_hierarchy / "native.tsv"
    raw.write_text(pairs)
    with pytest.raises(ValueError, match="pair"):
        audit(sql_hierarchy, raw)


def test_sql_audit_rejects_wrong_daughter(sql_hierarchy):
    path = sql_hierarchy / "native/mkad/nodes/Root/sqltable.Root"
    path.write_text(path.read_text().replace("C.fa", "Node1.fa"))
    with pytest.raises(ValueError, match="Wrong daughter"):
        audit(sql_hierarchy)


def test_sql_audit_rejects_incomplete_expansion(sql_hierarchy):
    path = sql_hierarchy / "native/mkad/nodes/Root/Root.expandedGroups.txt"
    path.write_text("R:H1,H3,H4\n")
    with pytest.raises(ValueError, match="assignments differ"):
        audit(sql_hierarchy)


def test_threaded_search_preserves_query_shard_count():
    assert search_workers(96, 4) == search_workers(24, 1) == 24
    assert search_workers(8, 4) == search_workers(2, 1) == 2
    for cpus, threads in [(0, 1), (24, 0), (24, -1), (24, 5), (2, 3)]:
        with pytest.raises(ValueError, match="evenly divide"):
            search_workers(cpus, threads)


def test_stage_and_restore_ids(tmp_path):
    inputs, work = tmp_path / "source", tmp_path / "work"
    inputs.mkdir()
    work.mkdir()
    files = {"species.A.fa": b">A.1 comment\nACDX\nEF\n",
             "species_B.fasta": b">B.2\nGHKI\n"}
    for name, data in files.items():
        (inputs / name).write_bytes(data)
    hashes = tmp_path / "inputs.sha256"
    hashes.write_text("".join(f"{sha256(data).hexdigest()}  {name}\n"
                              for name, data in files.items()))
    guide = tmp_path / "source.nwk"
    guide.write_text("(species.A:0.2,species_B:0.4)0.95;\n")

    stage(inputs, hashes, guide, work)
    assert (work / "input/species.A.fa").read_bytes() == b">H000000001\nACDX\nEF\n"
    assert (work / "input/species_B.fa").read_bytes() == b">H000000002\nGHKI\n"

    root = work / "native/mkad/nodes/Root"
    root.mkdir(parents=True)
    (root / "Root.expandedGroups.txt").write_text("Root1:H000000001,H000000002\n")
    convert(work)
    assert (work / "orthogroups.txt").read_text() == "Root1: A.1 B.2\n"


@pytest.mark.parametrize("row", ["Root1:H1,H1", "Root1:H1,H2", "Root1:H1,H3"])
def test_reject_bad_node_members(tmp_path, row):
    groups = tmp_path / "groups.txt"
    groups.write_text(row + "\n")
    with pytest.raises(ValueError):
        list(group_rows(groups, {"H1": ("A", "A1"), "H2": ("B", "B1")}, {"A"}))


@pytest.mark.parametrize("result", [">H1\nac-d\n>H2\n-ccd\n", ">H1\nac-d\n>H2\n-ccx\n"])
def test_long_alignment_preserves_ids_and_residues(tmp_path, monkeypatch, result):
    source, dest = tmp_path / "input.fa", tmp_path / "aligned.fa"
    source.write_text(">H1\nACD\n>H2\nCCD\n")
    monkeypatch.setattr(hieranoid_long_alignment.subprocess, "run",
                        lambda args, **kwargs: CompletedProcess(args, 0, stdout=result))
    if "ccx" in result:
        with pytest.raises(ValueError, match="changed a sequence"):
            hieranoid_long_alignment.align(source, dest, "mafft")
        assert not dest.exists()
    else:
        hieranoid_long_alignment.align(source, dest, "mafft")
        assert dest.read_text() == ">H1\nAC-D\n>H2\n-CCD\n"


def test_resume_reuses_only_verified_complete_nodes(tmp_path):
    work, previous = tmp_path / "work", tmp_path / "previous"
    for directory in (work, previous):
        (directory / "native/mkad").mkdir(parents=True)
        (directory / "guide.nwk").write_text("((A,B)Node1,C)Root;\n")
        (directory / "protein_ids.tsv").write_text(
            "staged_id\tspecies\toriginal_id\nH1\tA\ta\nH2\tB\tb\nH3\tC\tc\n")
        for name in ("input.sha256", "source.commit", "runtime.lock", "runtime-extra.sha256"):
            (directory / name).write_text("pinned\n")
    complete = previous / "native/mkad/nodes/Node1"
    complete.mkdir(parents=True)
    (complete / "Node1.expandedGroups.txt").write_text("Node11:H1,H2\n")
    for name in ("Node1.groups.txt", "Node1.mappings.txt", "Node1.OGTree.txt", "sqltable.Node1"):
        (complete / name).write_text("native output\n")
    partial = previous / "native/mkad/nodes/Root"
    partial.mkdir()
    (partial / "partial.fa").write_text("unverified\n")
    report = StringIO()
    assert plan(work, previous, report) == ["Root"]
    assert "nodes/Node1/Node1.expandedGroups.txt" in report.getvalue()
    assert (work / "native/mkad/nodes/Node1/Node1.expandedGroups.txt").read_text() == "Node11:H1,H2\n"
    assert not (work / "native/mkad/nodes/Root").exists()
