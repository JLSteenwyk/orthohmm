"""Seal J028 archived baselines and J029 technical replay before empirical inference."""
import argparse
from itertools import product
from pathlib import Path

import empirical_archive as archive
import mixed_stream_check as audit
from common import digest, timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table

MODES,ARMS = archive.cli.MODES,archive.cli.ARMS
ORDER = ("ob","ygob","three","qfo")
LOCAL = Path(__file__).parent


def driver():
    return {**archive.driver(),**audit.driver(),**code(__file__)}


def paths(root):
    return [root/f"J028-audit-{i}" for i in range(8)]+[root/f"J029-{m}" for m in MODES]


def index(rows,fields):
    mapping = {}
    for row in rows:
        key = tuple(row[k] for k in fields)
        if key in mapping:
            raise ValueError("Repeated result")
        mapping[key] = row
    return mapping


def archived(root):
    records = []
    pins = {key:digest(archive.HERE/key) for key in archive.INDEX}
    reference = index(tab(LOCAL/"BENCHMARK_SUMMARY.tsv"),("experiment","mode","benchmark"))
    genes,rates = [],[]
    for i,(ds,mode) in enumerate(product(ORDER,MODES)):
        folder = paths(root)[i]
        msg = verify(folder)
        if (msg["source"]!=pins or msg["driver"]!=archive.driver() or msg["dataset"]!=ds
                or msg["mode"]!=mode):
            raise ValueError("Wrong baseline source")
        files = index(tab(folder/"files.tsv"),("arm",))
        scores = index(tab(folder/"scores.tsv"),("arm","endpoint"))
        by_gene = index(tab(folder/"overlap.tsv"),("arm","singletons")) if ds=="ob" else {}
        endpoints = ("VGNC","SwissTrees","TreeFam-A") if ds=="qfo" else (archive.raw_score.STUDIES[ds],)
        for arm in ARMS:
            record = files.pop((arm,))
            if record["dataset"]!=ds or record["mode"]!=mode:
                raise ValueError("Arm mismatch")
            _,expected = archive.cli.reference(ds,mode,arm)
            archive.same({k:v for k,v in record.items() if k!="inputs"},expected)
            if record["inputs"]!=expected["input_sha"]:
                raise ValueError("Unexpected input")
            records.append(dict(dataset=ds,mode=mode,arm=arm,job=msg["job"],source=expected["source"],
                       proteins=record["genes"],proteomes=archive.cli.SIZES[ds],
                       products=record["file_count"],inputs=record["inputs"],
                       scientific_files=record["scientific_files"],search=record["search"],
                       receipt=digest(folder/"verified.json")))
            for end in endpoints:
                row = scores.pop((arm,end))
                if end!="YGOB":
                    baseline = reference.pop(("R138" if arm=="recovery" else "e5c44d89",mode,end))
                    archive.metrics.check_axes(row,baseline)
                expected = archive.one("R827_scores",dataset=ds,arm=arm,endpoint=end,
                                       configuration="OrthoHMM2-"+mode.title())
                archive.metrics.check_axes(row,expected,archive.metrics.RAW)
                if (row["dataset"]!=ds or row["mode"]!=mode or row["units"]!=expected["units"]
                        or row["counts_sha"]!=expected["counts_sha"]):
                    raise ValueError("Changed statistics")
                rates.append(row)
                if ds=="ob":
                    for single in ("retain","omit"):
                        entry = by_gene.pop((arm,single))
                        if entry["counts_sha"]!=row["counts_sha"]:
                            raise ValueError("Gene and pair inventories differ")
                        genes.append(entry)
        if files or scores or by_gene:
            raise ValueError("Unexpected baseline data")
    if reference or (len(records),len(genes),len(rates))!=(16,8,24):
        raise ValueError("Incomplete baseline data")
    for ds in ORDER:
        group = [r for r in records if r["dataset"]==ds]
        if any(len({r[k] for r in group})!=1 for k in ("inputs","search","proteins")):
            raise ValueError("Unmatched primary search")
    return records,genes,rates


def replay(root,mode):
    folder = root/f"J029-{mode}"
    current = verify(folder)
    if (current["source"]!=sources(audit.paths(root,mode)) or current["driver"]!=audit.driver()
            or current["choice"]!=audit.replay.lock.choice(root,mode)):
        raise ValueError("Different method or deployment verification")
    rows = index(tab(folder/"replay.tsv"),("key","view"))
    prev = index(tab(root/f"J024-replay-{mode}/replay.tsv"),("key","view"))
    if set(rows)!=set(prev) or len(rows)!=40:
        raise ValueError("Missing history/view")
    for idx,item in rows.items():
        prior = prev[idx]
        if any(item[k]!=v for k,v in prior.items() if k!="policy") or item["mode"]!=mode:
            raise ValueError("Intervention differs")
    totals = {k:sum(int(r[k]) for r in rows.values()) for k in
              ("batches","interactions","added","dropped","edits","ambiguous","greedy_splits")}
    return dict(mode=mode,job=current["job"],views=len(rows),**totals,receipt=digest(folder/"verified.json"))


def run(dest):
    root = base()
    clock = {}
    dest.mkdir()
    inputs,initial = sources(paths(root)),driver()
    rates_hash = digest(LOCAL/"BENCHMARK_SUMMARY.tsv")
    with timed(clock,"inventory"):
        records,genes,rates = archived(root)
        table(dest/"inventory.tsv",records)
        table(dest/"overlap.tsv",genes)
        table(dest/"controls.tsv",rates)
    with timed(clock,"parity"):
        table(dest/"replay.tsv",[replay(root,m) for m in MODES])
    if (inputs!=sources(paths(root)) or initial!=driver()
            or rates_hash!=digest(LOCAL/"BENCHMARK_SUMMARY.tsv")):
        raise ValueError("Changed verification inputs")
    finish(dest,clock,inputs,initial,benchmarks=rates_hash)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    run(base()/p.parse_args().output)
