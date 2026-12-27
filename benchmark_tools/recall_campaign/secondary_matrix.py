"""R809. Capture every proposal, score and E-value, before the significance gate.

R709 component replay; never evidence of a successful production run or timing.
"""
import faulthandler
import hashlib
import os
import shutil
import sys
from unittest.mock import patch

import numpy as np

from common import HERE, REC, digest, read, task_cpus, write
from panel import rows
from report import table
import recovery_replay as replay
from orthohmm.search import engine, missing_taxa, prefilter, secondary, viterbi


def key(a):
    return hashlib.sha256(np.ascontiguousarray(a)).hexdigest()


def check_scores(query, db, pending, result, raw, threshold):
    q, t = result.query_indices, result.target_indices
    active = pending >= 0
    if (pending.shape[0] != len(query.lengths) or len(q) != result.candidate_count
            or not np.array_equal(q, np.nonzero(active)[0])
            or not np.array_equal(t, pending[active]) or np.any(t >= len(db.lengths))):
        raise ValueError("Candidate order or population")
    denom = np.sqrt(query.lengths[q].astype(float) * db.lengths[t])
    values = result.evalues
    if (not np.all(denom > 0) or raw.shape != q.shape or values.shape != q.shape
            or not np.array_equal(result.scores, raw / denom) or not np.all(np.isfinite(values))
            or np.any(values < 0) or np.any(raw < 0)):
        raise ValueError("Invalid scores")
    return dict(width=pending.shape[1], proposals=len(raw), significant=int((values < threshold).sum()),
                max_raw=int(raw.max(initial=0)), pending=key(pending), query=key(q), target=key(t),
                raw=key(raw), normalized=key(result.scores), evalues=key(values))


class Monitor:
    def __init__(self, dest, backend, threshold):
        self.dest, self.backend, self.threshold = dest, backend, threshold
        self.seeds, self.blocks, self.raw = [], [], []
        self.prefilter = secondary.coherent_targets
        self.loader = prefilter._load_c_prefilter
        self.standard = missing_taxa._score

    def select(self, query, target, threads, *, reduced_codes):
        # The two methods share the index builder, but not the seed run loop.
        if self.backend == "native":
            lib, available = self.loader()
            if not available or not hasattr(lib, "coherent_reduced_targets_c"):
                raise ValueError("Native secondary selector absent")
            result = self.prefilter(query, target, threads, reduced_codes=reduced_codes)
        else:
            with patch.object(prefilter, "_load_c_prefilter", return_value=(None, False)):
                result = self.prefilter(query, target, threads, reduced_codes=reduced_codes)
        if (result.dtype != np.int32 or len(result) != query.num_sequences
                or np.any(result < -1) or np.any(result >= target.num_sequences)):
            raise ValueError("Invalid secondary selection")
        self.seeds.append(dict(taxon=len(self.seeds), requests=len(result),
                               proposed=int((result >= 0).sum()), choice=key(result)))
        return result

    def score_block(self, *args, n_threads):
        if n_threads != task_cpus():
            raise ValueError("Unexpected CPU count")
        if self.backend == "native":
            val = viterbi.batch_viterbi_multipair_c(*args, n_threads=n_threads)
        else:
            val = viterbi.batch_viterbi_c(*args, n_threads=n_threads, xdrop=0, use_avx2=False)
        self.raw.append(val)
        return val

    def score(self, query, db, matrix, threads, sizes, candidates):
        n = len(self.blocks)
        print("block", n, "targets", len(self.seeds), self.backend, flush=True)
        prefix = self.dest / f"block-{n}"
        np.save(str(prefix)+"-pending.npy", candidates, allow_pickle=False)
        before = key(candidates)
        self.raw = []
        result = self.standard(query, db, matrix, threads, sizes, candidates)
        raw = np.concatenate(self.raw)
        for name, values in (("raw", raw), ("norm", result.scores), ("eval", result.evalues)):
            np.save(str(prefix)+f"-{name}.npy", values, allow_pickle=False)
        record = check_scores(query, db, candidates, result, raw, self.threshold)
        if before != record["pending"]:
            raise ValueError("Proposal array changed in scoring")
        self.blocks.append(dict(block=n, chunks=len(self.raw), **record))
        self.raw = []
        table(self.dest/"blocks.tsv", self.blocks)
        table(self.dest/"choices.tsv", self.seeds)
        print("verified", n, record["proposals"], record["significant"], flush=True)
        return result


def run(label):
    faulthandler.enable()
    backend = label.split("-")[1]
    if backend not in ("native", "scalar") or task_cpus() != 4:
        raise ValueError("Expected R809 template")
    if shutil.disk_usage(REC).free < 220*2**30:
        raise ValueError("Insufficient reserve")
    dest = REC/"results"/label
    dest.mkdir()
    pin = read(replay.PRIOR/"metrics.json")
    parent = digest(REC/"results/R708-qfo/verified.json")
    guard, = {row["parent"] for row in rows(HERE/"R709_checks.tsv")}
    if guard != parent or not engine.is_c_available():
        raise ValueError("Wrong parent or kernel")
    observer = Monitor(dest, backend, pin["metadata"]["evalue_threshold"])
    clock = {}
    # Disallow a silent fallback from the requested kernel.
    with patch.object(secondary, "coherent_targets", observer.select), \
         patch.object(missing_taxa, "_score", observer.score), \
         patch.object(engine, "batch_viterbi_multipair_c", observer.score_block), \
         patch.object(engine, "batch_viterbi_c", side_effect=ValueError("Unexpected C fallback")), \
         patch.object(engine, "batch_viterbi_score", side_effect=ValueError("Unexpected JIT fallback")):
        row = replay.replay(dest, parent, clock)
    if (sum(r["proposed"] for r in observer.seeds) != row["recovery_candidates"]
            or sum(r["proposals"] for r in observer.blocks) != row["recovery_candidates"]
            or sum(r["significant"] for r in observer.blocks) != row["recovery_significant_hits"]
            or len(observer.seeds) != pin["counts"]["species"]):
        raise ValueError("Secondary plan did not close")
    table(dest/"checks.tsv", [row])
    write(dest/"verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset=backend, clock=clock,
          parent=parent, script=digest(__file__), driver=digest(replay.__file__),
          files={f.name:digest(f) for f in sorted(dest.iterdir()) if f.is_file()}))


if __name__ == "__main__":
    run(sys.argv[1])
