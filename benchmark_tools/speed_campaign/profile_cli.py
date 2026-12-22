"""Linux development diagnostic. Do not use instrumented times in the final panel."""
import argparse
from collections import defaultdict
from contextlib import nullcontext
from functools import wraps
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import sys
from time import perf_counter, process_time


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def inputs(archive, size):
    if size == 3:
        source = archive / "benchmarks/results/orthohmm_generations_20261022_v2/input"
        plan = archive / "manuscript/hmm_frontier_20261020/assets_speed/plan.json"
        rows = json.loads(plan.read_text())["input"]
        expected = {Path(r["path"]).name: r["sha256"] for r in rows}
    else:
        source = archive / "benchmarks/results/orthofinder_v3_diamond/input"
        run = {4: "01", 8: "03", 12: "08"}[size]
        panel = archive / "benchmarks/results/threadripper_scaling_v1"
        phy = panel / ("run_" + run) / "orthohmm_satellite_v2/orthohmm_phylogeny"
        rows = json.loads((phy / "provenance_manifest.json").read_text())["input_proteomes"]
        expected = {r["filename"]: r["sha256"] for r in rows}
    if len(expected) != size or any(Path(x).name != x for x in expected):
        raise ValueError("invalid source manifest")
    for name, checksum in expected.items():
        if digest(source / name) != checksum:
            raise ValueError(f"unexpected input: {name}")
    return source, expected


def pin_cores(count):
    cores = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        key = (topology / "thread_siblings_list").read_text().strip()
        cores.setdefault(key, cpu)
    cpus = list(cores.values())[:count]
    if len(cpus) != count:
        raise RuntimeError(f"Only {len(cpus)} physical cores available")
    os.sched_setaffinity(0, cpus)
    return cpus


def evidence(hit):
    def fingerprint(array):
        return hashlib.sha256(memoryview(array).cast("B")).hexdigest()
    return {k: fingerprint(getattr(hit, k))
            for k in ("target_indices", "query_indices", "scores", "evalues")}


def graph_evidence(edges, clusters):
    """Fingerprint each pass before its partition is overwritten."""
    columns = {}
    for name in ("sources", "targets", "weights"):
        array = getattr(edges, name)
        data = memoryview(array)
        columns[name] = [array.dtype.str, hashlib.sha256(
            data if data.c_contiguous else data.tobytes()).hexdigest()]
    return dict(genes=len(edges.gene_names), edges=len(edges.sources),
                names=hashlib.sha256("\n".join(edges.gene_names).encode()).hexdigest(),
                columns=columns, clusters=digest(clusters))


def instrument(directory, pipeline=None):
    import orthohmm.search.engine as engine
    import orthohmm.search.profile_expansion as expansion
    import orthohmm.search.viterbi as viterbi
    import orthohmm.phylogeny_pipeline as phy

    # Workers inherit the wrappers via fork. Each process writes its own trace.
    def emit(**row):
        with (directory / f"{os.getpid()}.jsonl").open("a") as log:
            log.write(json.dumps(row, sort_keys=True) + "\n")

    def wrap(fn, stage):
        @wraps(fn)
        def measure(*args, **kwargs):
            start, cpu = perf_counter(), process_time()
            value = fn(*args, **kwargs)
            record = dict(stage=stage, seconds=perf_counter()-start)
            if stage == "execute_leiden" and kwargs.get("edges") is not None:
                clusters = Path(args[1]) / "orthohmm_working_res" / "orthohmm_edges_clustered.txt"
                record["graph"] = graph_evidence(kwargs["edges"], clusters)
                record.update(seed=kwargs.get("seed", 0), resolution=args[0],
                              isolates=kwargs.get("include_isolates", False))
                native = sys.modules.get("leidenalg._c_leiden")
                if native:
                    record["leiden_extension"] = digest(Path(native.__file__))
            if stage == "_run_to_file":
                record.update(stage=args[2], family=args[1].stem, command=list(args[0]))
            elif stage not in ("reconcile_gene_tree", "_root_external_gene_tree",
                               "execute_leiden", "expand_profiles"):
                record["cpu"] = process_time()-cpu
            if stage == "expansion._score_profile_pairs":
                record["expansion"] = expansion_evidence(args[6], value)
            scorer = stage.removeprefix("expansion.")
            if scorer.startswith("batch_viterbi"):
                record["scored_pairs"] = len(value)
                if scorer == "batch_viterbi_multipair_c":
                    lib, available = viterbi._load_c_hmm()
                    if not available:
                        raise RuntimeError("Lost native library after multipair call")
                    # Maximum compiled width; individual groups may use fewer lanes.
                    record["max_width"] = (lib.hmm_multipair_width()
                        if hasattr(lib, "hmm_multipair_width") else 8 if lib.hmm_have_avx2() else 1)
            if stage == "batch_estimate_evalues":
                scores = args[0]
                if scores.ndim != 1 or scores.dtype.name != "int32":
                    raise ValueError("Expected int32 raw Viterbi scores")
                record["raw"] = dict(count=len(scores), sha256=hashlib.sha256(scores).hexdigest())
            if stage == "_filter_significant_indexed":
                record.update(query=value.query_species, target=value.target_species,
                              count=value.candidate_count, kept=len(value.scores),
                              candidates=evidence(args[0]), hits=evidence(value))
            emit(**record)
            return value
        return measure

    if pipeline is not None:
        # The CLI's profile_expansion timer also includes two graph passes.
        # Keep these calls in trace order; process_time misses child CPU.
        pipeline.execute_leiden = wrap(pipeline.execute_leiden, "execute_leiden")
        expansion.expand_profiles = wrap(expansion.expand_profiles, "expand_profiles")
    cls = engine.SpeciesSequences
    cls.from_fasta = staticmethod(wrap(cls.from_fasta, "parse_encode"))
    for stage in ("prepare_kmer_index", "prefilter_candidates", "build_profiles_batch",
                  "batch_viterbi_score", "batch_viterbi_multipair_c", "batch_viterbi_c",
                  "batch_estimate_evalues", "_filter_significant_indexed"):
        setattr(engine, stage, wrap(getattr(engine, stage), stage))
    for stage in ("_run_to_file", "reconcile_gene_tree", "_root_external_gene_tree",
                  "apply_satellite_membership_constraints", "_write_stage_outputs"):
        setattr(phy, stage, wrap(getattr(phy, stage), stage))
    for stage in ("batch_viterbi_score", "batch_viterbi_multipair_c", "batch_viterbi_c",
                  "load_global_sequence_database", "build_cluster_profiles", "_pack_profiles",
                  "prefilter_candidates", "_score_profile_pairs", "compute_profile_self_thresholds",
                  "build_strict_profile_edges"):
        setattr(expansion, stage, wrap(getattr(expansion, stage), "expansion." + stage))


def expansion_evidence(pairs, scores):
    if pairs.shape != (len(scores), 2) or scores.ndim != 1:
        raise ValueError("Invalid expansion score dimensions")
    return dict(count=len(scores), pairs=hashlib.sha256(pairs).hexdigest(),
                scores=hashlib.sha256(scores).hexdigest())


def summarize(directory, size, *, expected_pairs=None):
    sums = defaultdict(lambda: dict(calls=0, seconds=0.0))
    pairs = {}
    raw = {}
    expansion = []
    for path in sorted(directory.glob("*.jsonl")):
        pending = None
        with path.open() as f:
            for line in f:
                row = json.loads(line)
                entry = sums[row["stage"]]
                entry["calls"] += 1
                entry["seconds"] += row["seconds"]
                if "cpu" in row:
                    entry["cpu"] = entry.get("cpu", 0) + row["cpu"]
                if "scored_pairs" in row:
                    entry["scored_pairs"] = entry.get("scored_pairs", 0) + row["scored_pairs"]
                if "max_width" in row:
                    if entry.setdefault("max_width", row["max_width"]) != row["max_width"]:
                        raise ValueError("Inconsistent native widths")
                if "expansion" in row:
                    expansion.append(row["expansion"])
                if "raw" in row:
                    if pending is not None:
                        raise ValueError("Duplicate raw score batch")
                    pending = row["raw"]
                if "hits" in row:
                    key = (row["query"], row["target"])
                    if key in pairs:
                        raise ValueError("duplicate pair")
                    pairs[key] = {k: row[k] for k in ("count", "kept", "candidates", "hits")}
                    if pending is not None:
                        if pending["count"] != row["count"]:
                            raise ValueError("Wrong raw score count")
                        raw[key] = pending["sha256"]
                        pending = None
        if pending is not None:
            raise ValueError("Orphaned raw score batch")
    names = {q for q, _ in pairs}
    expected = ({(q, t) for q in names for t in names}
                if expected_pairs is None else set(expected_pairs))
    if len(names) != size or set(pairs) != expected:
        raise ValueError("missing directed comparisons")
    if not any(k.startswith("batch_viterbi") for k in sums):
        raise ValueError("no CPU scoring observed")
    for prefix, records in (("", pairs.values()), ("expansion.", expansion)):
        counts = [entry["scored_pairs"] for stage, entry in sums.items()
                  if stage.startswith(prefix + "batch_viterbi") and "scored_pairs" in entry]
        if counts and sum(counts) != sum(row["count"] for row in records):
            raise ValueError("CPU scoring count mismatch: " + (prefix or "search"))
    if raw and set(raw) != {key for key, row in pairs.items() if row["count"]}:
        raise ValueError("Incomplete raw score traces")
    raw_scores = [dict(query=q, target=t, sha256=raw[q,t]) for q,t in sorted(raw)]
    return dict(summed_worker_times=sums, expansion=expansion, raw_scores=raw_scores, comparisons=[
        dict(query=q, target=t, **pairs[q, t]) for q, t in sorted(pairs)])


def alignment_trial(root, policy, kalign, manifest):
    if policy is None:
        return nullcontext()
    from alignment_screen import screen
    from simulation_policy_cli import options

    programs = [Path(shutil.which(tool) or tool) for tool in ("mafft", "FastTree")]
    if kalign:
        programs.append(kalign.resolve(strict=True))
    manifest["trial"] = dict(
        name=policy, tools={str(p): digest(p) for p in programs},
        screen=digest(Path(__file__).with_name("alignment_screen.py")))
    if policy == "exact":
        return nullcontext()
    return screen(False, root/"out", "mafft", **options(policy, kalign))


def prepared_inputs(directory, size):
    source = directory.resolve(strict=True)
    hashes = {f.name: digest(f) for f in sorted(source.iterdir())}
    if size < 2 or size != len(hashes):
        raise ValueError("Wrong number of prepared simulation proteomes")
    return source, hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("size", type=int)
    parser.add_argument("mode", choices=("seq", "phy"))
    parser.add_argument("--prepared-input", type=Path,
                        help="Use a simulation input directory instead of the scaling panel")
    parser.add_argument("--cores", type=int, default=32)
    parser.add_argument("--cli-order", action="store_true",
                        help="Omit the canonical override to diagnose the production default")
    parser.add_argument("--screen-policy", choices=("exact", "fast_mafft", "retree_two", "kalign"))
    parser.add_argument("--gene-strategy", choices=("auto", "retree2"), default="auto")
    parser.add_argument("--kalign", type=Path)
    args = parser.parse_args()
    if args.gene_strategy != "auto" and (args.mode != "phy" or args.screen_policy or args.cli_order):
        parser.error("A production gene strategy requires canonical Phy without research overrides")
    if args.screen_policy and (args.mode != "phy" or args.cli_order):
        parser.error("Alignment screens require canonical Phy")
    if (args.screen_policy == "kalign") != bool(args.kalign):
        parser.error("Provide --kalign only and always for the Kalign screen")
    if multiprocessing.get_start_method() != "fork":
        parser.error("Linux fork workers required for diagnostic hooks")
    cpus = pin_cores(args.cores)
    if args.prepared_input:
        source, hashes = prepared_inputs(args.prepared_input, args.size)
    elif args.size not in (3, 4, 8, 12):
        parser.error("Scaling inputs require 3, 4, 8 or 12 proteomes")
    else:
        source, hashes = inputs(args.archive.resolve(), args.size)
    root = args.output.resolve()
    root.mkdir()
    for sub in ("input", "out", "trace"):
        (root / sub).mkdir()
    for name in hashes:
        (root / "input" / name).symlink_to(source / name)
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    import orthohmm
    import orthohmm.orthohmm as pipeline

    instrument(root / "trace", pipeline)
    package = Path(orthohmm.__file__).resolve().parent
    flags = [str(root / "input"), "-o", str(root / "out"), "-c", str(args.cores),
             "--threads_per_worker", "4", "--accuracy_profile", "high_sensitivity",
             "--clustering", "leiden",
             "--cpm_resolution", "0.1", "--stop", "infer",
             "--metrics_json", str(root / "metrics.json")]
    if not args.cli_order:
        flags += ["--search_result_order", "canonical"]
    if args.mode == "phy":
        flags += ["--phylogeny", "reconcile", "--species_tree_mode", "infer",
                  "--aligner", "mafft", "--tree_builder", "FastTree",
                  "--phylogeny_candidates", "satellite_v2", "--phylogeny_root_rule",
                  "species_overlap", "--phylogeny_pair_rule", "positive_paralogy",
                  "--species_tree_rooting", "min_variance"]
        if args.gene_strategy != "auto":
            flags.extend(["--mafft_gene_strategy", args.gene_strategy])
    manifest = dict(package=str(package), inputs=hashes, cpus=cpus, flags=flags,
                    python=sys.executable, job=os.getenv("SLURM_JOB_ID"),
                    load=os.getloadavg(), code={str(p.relative_to(package)): digest(p)
                    for p in package.rglob("*") if p.suffix in (".py", ".so")})
    trial = alignment_trial(root, args.screen_policy, args.kalign, manifest)
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2))
    sys.argv = ["orthohmm", *flags]
    with trial:
        try:
            pipeline.main(flags)
        except SystemExit as exc:
            if exc.code not in (0, None):
                raise
    metrics = json.loads((root / "metrics.json").read_text())
    if metrics["status"] != "complete":
        raise RuntimeError("CLI did not finish")
    report = summarize(root / "trace", args.size)
    if sum(r["count"] for r in report["comparisons"]) != metrics["counts"]["search_candidates"]:
        raise ValueError("candidate count changed")
    (root / "profile.json").write_text(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
