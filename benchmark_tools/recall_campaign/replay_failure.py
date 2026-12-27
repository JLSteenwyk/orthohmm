"""R808. Bound the incomplete R743a stock run. No inference or partial score."""
from ast import literal_eval
import os
import sys

from common import HERE, REC, digest, read, write
from panel import rows
from report import table
import stock_graph as stock


def trace(log, expected):
    for fragment in ("Fatal Python error: Segmentation fault", "Garbage-collecting",
                     "read_index_clusters", "line 47 in recover_families"):
        if fragment not in log:
            raise ValueError("Different observed stack")
    graph = [literal_eval(line.removeprefix("stock pass ")) for line in log.splitlines()
             if line.startswith("stock pass ")]
    if len(graph) != 4 or graph != expected:
        raise ValueError("Missing graph layers")
    return graph


def run(label):
    dest = REC / "results" / label
    dest.mkdir()
    stamp, = rows(HERE/"R743a_jobs.tsv")
    source = REC/"results/failed_110455_R743-qfo"
    seq = source/"seq"
    phy = source/"phy"
    log = REC/"logs/r743qfo-110455.log"
    if (stamp["job"] != "110455" or stamp["status"] != "1" or digest(log) != stamp["sha256"]
            or "SIGSEGV: 11" not in log.read_text() or (source/"verified.json").exists()
            or any((phy/k).exists() for k in ("observed.json","metrics.json","out/orthohmm_phylogeny"))):
        raise ValueError("Expected an incomplete two-mode readback")
    plans = [read(x/"replay.json") for x in (seq, phy)]
    stock_pin, = {r["stock"] for r in rows(HERE/"R726_replay.tsv")}
    backend = read(seq/"observed.json")
    if (any(p["stock"] != stock_pin or p["worker"] != digest(stock.WORKER) for p in plans)
            or backend["stock"] != stock_pin or [p["phy"] for p in plans] != [False, True]):
        raise ValueError("Changed worker or stock build")
    layers = stock.stages(trace((phy/"replay.log").read_text(), backend["passes"]), "qfo")
    a, baseline, _ = stock.original("qfo", "seq")
    b, expected, _ = stock.original("qfo", "phy")
    if [str(a), str(b)] != [p["source"] for p in plans]:
        raise ValueError("Unexpected primary source")
    stock.counters(read(a/"metrics.json"),read(seq/"metrics.json"),stock.counts(seq),False)
    trees, local = stock.products(seq/"out",a,baseline)
    if trees or local != 8 or stock.fingerprint(phy) != expected["search"]:
        raise ValueError("Unexpected primary inputs or Seq product")
    work = stock.src.WORK
    paths = [stock.src.EDGES, *(work/("phylogeny_candidate_"+k) for k in
                              ("merges.json","seeds.tsv","superfamilies.txt"))]
    sha = [digest(phy/"out"/k) for k in paths]
    if (sha != [digest(b/"out"/k) for k in paths] or expected["edges"] != sha[0] or
            digest(phy/"out"/work/"orthohmm_edges_clustered.txt") != sha[-1]):
        raise ValueError("Changed downstream inputs")
    data = dict(attempt=stamp["job"], status="incomplete", source_seq=baseline["source"],
                source_phy=expected["source"], seq_files=local, seq_product=baseline["scientific_files"],
                passes=len(layers), phy_search=expected["search"], phy_edges=sha[0],
                phy_merges=sha[1], phy_seeds=sha[2], phy_candidates=sha[3],
                observed_at="read_index_clusters", diagnosis="unresolved",
                stock=stock_pin, worker=digest(stock.WORKER), log=digest(phy/"replay.log"),
                parent=stamp["sha256"])
    table(dest/"boundary.tsv", [data])
    table(dest/"layers.tsv", layers)
    print(data, flush=True)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"], dataset="qfo",
          script=digest(__file__), files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
