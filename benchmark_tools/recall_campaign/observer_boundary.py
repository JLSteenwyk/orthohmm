"""R890. Link both limited telemetry exports to the incomplete R836 replay."""
from ast import literal_eval
import os
import sys

import stock_observed as driver
from common import HERE, REC, digest, read, write
from report import table
from validation_register import records

stock = driver.stock
ERROR = "ValueError: Inconsistent score for repeated HMM hit"


def failure(log, metrics, expected):
    if (not log.rstrip().endswith(ERROR) or metrics.get("error") != ERROR
            or metrics.get("status") != "failed" or "in _leaders" not in log):
        raise ValueError("Unexpected outcome")
    parsed = [literal_eval(row.removeprefix("stock pass ")) for row in log.splitlines()
              if row.startswith("stock pass ")]
    if len(parsed) != 4 or parsed != expected:
        raise ValueError("Changed graph path")
    return parsed


def run(label):
    dest = REC / "results" / label
    dest.mkdir()
    root = REC / "results/R836-qfo"
    seq, phy = root/"seq", root/"phy"
    job, = records("R836_jobs")
    parent = REC / "logs" / ("r836qfo-"+job["job"]+".log")
    binding = read(root/"observer.json")
    if (digest(parent) != job["sha256"] or job["status"] != "1"
            or "returned non-zero exit status 1" not in parent.read_text()
            or binding != dict(worker=digest(driver.WORKER), observer=digest(driver.EXE),
                               stock=digest(stock.__file__), driver=digest(driver.__file__), job=job["job"])
            or digest(root/"stock_worker.py") != binding["worker"]
            or (root/"verified.json").exists() or (phy/"observed.json").exists()
            or (phy/"out/orthohmm_phylogeny").exists()):
        raise ValueError("Not the observed incomplete attempt")
    pin, = {r["stock"] for r in records("R726_replay")}
    evidence = []
    for folder, name in ((seq,"R837a"), (phy,"R837b")):
        plan = read(folder/"replay.json")
        receipt = REC/"results"/(name+"-qfo")/"verified.json"
        ref = read(receipt)
        collected, = records(name+"_jobs")
        saved, = records(name+"_parity")
        if (plan["worker"] != binding["observer"] or plan["stock"] != pin or plan["phy"] != (folder == phy)
                or ref["source"] != "R836" or ref["observed"] != binding or ref["scope"] != folder.name
                or ref["receipt"] is not None or ref["job"] != collected["job"]
                or ref["script"] != digest(HERE/"stock_parity.py") or saved["mode"] != folder.name
                or saved["hits"] != digest(folder/"trace/hits.npz")
                or any(digest(receipt.parent/k) != v for k,v in ref["files"].items())):
            raise ValueError("Changed trace or reader")
        evidence.append(ref)
    if any(evidence[0][k] != evidence[1][k] for k in ("primary","native")):
        raise ValueError("Different reference for Seq and Phy")
    observed = read(seq/"observed.json")
    if observed["stock"] != pin or observed["search_reads"] != 1 or observed["raw_tree_reads"] != 0:
        raise ValueError("Unexpected Seq read count")
    passes = failure((phy/"replay.log").read_text(), read(phy/"metrics.json"), observed["passes"])
    layers = stock.stages(passes, "qfo")
    a, baseline, _ = stock.original("qfo","seq")
    b, expected, _ = stock.original("qfo","phy")
    if [str(a),str(b)] != [read(folder/"replay.json")["source"] for folder in (seq,phy)]:
        raise ValueError("Unexpected inputs")
    stock.counters(read(a/"metrics.json"),read(seq/"metrics.json"),stock.counts(seq),False)
    trees, local = stock.products(seq/"out",a,baseline)
    if (trees or local != 8 or stock.fingerprint(phy) != expected["search"]
            or stock.fingerprint(seq) != baseline["search"]):
        raise ValueError("Unexpected primary search or Seq product")
    work = stock.src.WORK
    paths = [stock.src.EDGES, *(work/("phylogeny_candidate_"+k) for k in
                              ("merges.json","seeds.tsv","superfamilies.txt"))]
    sha = [digest(phy/"out"/k) for k in paths]
    if (sha != [digest(b/"out"/k) for k in paths] or expected["edges"] != sha[0]
            or digest(phy/"out"/work/"orthohmm_edges_clustered.txt") != sha[-1]):
        raise ValueError("Changed Phy graph or seed families")
    data = dict(attempt=job["job"],status="incomplete",source_seq=baseline["source"],
                source_phy=expected["source"],seq_files=local,seq_product=baseline["scientific_files"],
                passes=len(layers),phy_search=expected["search"],phy_edges=sha[0],
                phy_merges=sha[1],phy_seeds=sha[2],phy_candidates=sha[3],observed_at="_leaders",
                diagnosis="unresolved",stock=pin,worker=binding["worker"],observer=binding["observer"],
                parent=job["sha256"],log=digest(phy/"replay.log"),seq_hits=digest(seq/"trace/hits.npz"),
                phy_hits=digest(phy/"trace/hits.npz"))
    table(dest/"boundary.tsv",[data])
    table(dest/"layers.tsv",layers)
    print(data,flush=True)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",
          script=digest(__file__),files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
