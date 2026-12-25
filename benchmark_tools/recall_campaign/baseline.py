"""Check canonical outputs against eligible pair inventories and independent scoring routines."""
import argparse
import os

import numpy as np

from common import REC, ARCHIVE, SPEED, PHY, digest, frozen, read, timed, write
from reference import BUSCO, Dataset
from scores import Outcome, fragmentation, group_stats
from panel import load, verify_table
from benchmark_tools.run_membership_hillclimb import score_orthobench, score_three_kingdoms
from benchmark_tools.audit_three_kingdoms_pair_counts import count


def main(dataset, dest):
    dest.mkdir(parents=True)
    log, results = {}, {}
    verify_table()
    panel = load()
    with timed(log, "reference"):
        data = Dataset(dataset)
        seq, phy, cand = (data.groups(stage) for stage in ("seq", "phy", "candidate"))
    with timed(log, "pairs"):
        pairs = data.pairs()
        pair_sha = digest(data.out / PHY / "orthohmm_pairwise_orthologs.tsv")
        if dataset == "qfo":
            audit = read(SPEED / "qcanread23-98170.json")
            if pair_sha != audit["inference"]["native"] or digest(
                    SPEED / "qcan23-98155/assessment.json") != audit["assessment"]:
                raise ValueError("Canonical scoring identity")
        np.save(dest / "pairs.npy", pairs, allow_pickle=False)

    for mode, groups in (("seq", seq), ("phy", phy), ("candidate", cand)):
        with timed(log, mode):
            metrics = read(frozen(dataset, "seq" if mode == "seq" else "phy") / "metrics.json")
            row = dict(groups=group_stats(groups, data.sp), endpoints={})
            if mode != "candidate":
                pred = frozen(dataset, mode) / "out/orthohmm_orthogroups.txt"
                row.update(sha=digest(pred), wall_s=metrics["wall_s"],
                           cpu_s=metrics["user_cpu_s"] + metrics["system_cpu_s"],
                           peak_process_tree_rss_bytes=metrics["peak_process_tree_rss_bytes"],
                           stages=metrics["stages"])
            for ref in data.refs:
                native = mode == "phy" and ref.qfo
                out = Outcome(ref, pairs=pairs) if native else Outcome(ref, groups=groups)
                detail = dict(**out.summary, **fragmentation(ref, groups),
                              absent=int((ref.positive & ~ref.present).sum()),
                              same_species=int((ref.positive & ref.present & ~ref.eligible).sum()))
                if mode != "candidate":
                    original = panel["OrthoHMM2-" + mode.title()][ref.name]
                    detail["historical"] = original
                    detail["delta_historical"] = [x-y for x, y in zip(out.score, original)]
                    if native:
                        if not np.array_equal(out.pred, ref.raw_predicted):
                            raise ValueError((ref.name, "raw mismatch", (out.pred != ref.raw_predicted).sum()))
                        if ref.name == "VGNC" and out.fp != ref.vgnc_fp:
                            raise ValueError("VGNC FP discrepancy")
                        official = audit["endpoints"][ref.name + " F"]
                        expected = tuple(official[k] for k in ("precision", "recall", "f1"))
                    elif dataset == "ob":
                        independent = score_orthobench(ARCHIVE, pred)
                        write(dest / (mode + "-orthobench.json"), independent)
                        expected = tuple(independent["details"][k]/100 for k in ("precision", "recall", "f_score"))
                    elif dataset == "three":
                        (dest / mode).mkdir()
                        independent = score_three_kingdoms(ARCHIVE, pred, dest / mode)
                        actual = count(BUSCO, pred)
                        expected = tuple(actual[k] for k in ("precision", "recall", "f_score"))
                        if abs(independent["scores"]["Three Kingdoms F1"]-expected[2]) > 1e-12:
                            raise ValueError("Native BUSCO mismatch")
                    else:
                        expected = None  # cross-species closure on canonical sequence groups
                    if expected is not None and not np.allclose(expected, out.score, atol=1e-14, rtol=0):
                        raise ValueError((ref.name, expected, out.summary))
                    detail["verified_native_score"] = expected
                row["endpoints"][ref.name] = detail
                print(mode, ref.name, out.summary, flush=True)
            results[mode] = row
    write(dest / "verified.json", dict(arms=results, native_sha=pair_sha, n_pairs=len(pairs),
          pair_keys_sha=digest(dest / "pairs.npy"), job=os.environ["SLURM_JOB_ID"], times=log,
          references={ref.name: ref.sources for ref in data.refs}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob", "three", "qfo"])
    p.add_argument("run")
    args = p.parse_args()
    main(args.dataset, REC / "results" / args.run)
