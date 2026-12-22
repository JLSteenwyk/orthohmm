"""Compare profile construction in fresh workers on identical saved seed clusters.

Use expansion_trial.py to regenerate the cluster file from a CLI checkpoint.
These are diagnostic replays, not production timing measurements.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def profile_hash(profiles):
    """Hash all profile fields in cluster order, independent of worker order."""
    from dataclasses import fields
    import numpy as np

    digest = hashlib.sha256()
    for key, profile in sorted(profiles.items()):
        digest.update(str(key).encode() + b":")
        for field in fields(profile):
            value = getattr(profile, field.name)
            digest.update(field.name.encode() + b":")
            if isinstance(value, np.ndarray):
                digest.update(repr((value.dtype.str, value.shape)).encode())
                digest.update(value.tobytes())
            else:
                digest.update(json.dumps(value, allow_nan=False).encode())
    return digest.hexdigest()


def trial(args):
    from orthohmm import accuracy
    from orthohmm.metrics import PipelineMetrics
    from orthohmm.search import profile_expansion as expansion
    from profile_cli import digest, pin_cores

    cpus = pin_cores(args.cores)
    package = Path(expansion.__file__).resolve().parent
    if package != (args.builds[0]/"orthohmm/search").resolve():
        raise ValueError("Unexpected application import")
    work = "orthohmm_working_res"
    manifest = json.loads((args.source/"manifest.json").read_text())
    inputs = args.source/"input"
    if any(digest(inputs/name) != expected for name, expected in manifest["inputs"].items()):
        raise ValueError("Changed FASTA")
    names = accuracy.load_accuracy_checkpoint(
        args.source/"out"/work/"high_sensitivity_checkpoint")[0]
    seeds = args.replay/work/"orthohmm_edges_clustered.txt"
    clusters = accuracy.read_index_clusters(str(seeds), names)
    db = expansion.load_global_sequence_database(str(inputs), list(manifest["inputs"]), names)
    args.out.mkdir()
    times = args.out/"times.json"
    with PipelineMetrics(str(times)) as metrics, metrics.stage("build"):
        profiles = expansion.build_cluster_profiles(clusters, names, db, "BLOSUM62", args.cores)
    expected = json.loads((args.replay/"result.json").read_text())["sizes"]["profiles"]
    if not profiles or len(profiles) != expected:
        raise ValueError("Profile count changed")
    modules = ["csrc/pair_align.so", "msa_profile.py", "profile_expansion.py", "msa_center_star.py"]
    result = dict(cpus=cpus, seeds=digest(seeds), profiles=len(profiles), identity=profile_hash(profiles),
                  code={name: digest(package/name) for name in modules},
                  **json.loads(times.read_text())["stages"]["build"])
    (args.out/"result.json").write_text(json.dumps(result, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "replay", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("builds", type=Path, nargs="+")
    parser.add_argument("--cores", type=int, required=True)
    parser.add_argument("--worker", action="store_true")
    args = parser.parse_args()
    if args.worker:
        trial(args)
        return
    args.out.mkdir()
    expected = None
    versions = {}
    for i, build in enumerate(args.builds + args.builds[::-1]):
        dest = args.out/str(i)
        env = dict(os.environ, PYTHONPATH=str(build.resolve()), OMP_NUM_THREADS=str(args.cores))
        subprocess.run([sys.executable, __file__, args.source, args.replay, dest, build,
                        "--cores", str(args.cores), "--worker"], env=env, check=True)
        result = json.loads((dest/"result.json").read_text())
        if versions.setdefault(build, result["code"]) != result["code"]:
            raise ValueError("Build changed during trial")
        key = {k: result[k] for k in ("cpus", "seeds", "profiles", "identity")}
        if expected is None:
            expected = key
        if expected != key:
            raise ValueError("Changed input, allocation or profile fields")
        print(i, build, result["profiles"], result["wall_s"],
              result["system_cpu_s"]+result["user_cpu_s"], result["peak_process_tree_rss_gib"],
              flush=True)


if __name__ == "__main__":
    main()
