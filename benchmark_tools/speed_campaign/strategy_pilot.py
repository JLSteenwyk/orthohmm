"""Compare a fresh production CLI with a screened policy, not a timing replicate."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

from compare_profiles import read
from panel_check import validate
from panel_run import check_alignment_policy, command_for, files_in, save
from profile_cli import digest, inputs, pin_cores

POLICIES = {"exact": "auto", "protected": "retree2"}


def verify_settings(metrics, provenance, policy, cpus, tools):
    strategy = POLICIES[policy]
    meta = metrics["metadata"]
    if (meta["mafft_gene_strategy"] != strategy or meta["cpu_budget"] != cpus
            or meta["search_total_threads"] != cpus or meta["search_result_order"] != "canonical"
            or meta["species_tree_mode"] != "infer" or meta["species_tree_rooting"] != "min_variance"
            or meta["phylogeny_candidates"] != "satellite_v2"
            or meta["phylogeny_root_rule"] != "species_overlap"
            or meta["phylogeny_pair_rule"] != "positive_paralogy"):
        raise ValueError("Different effective settings")
    check_alignment_policy(meta, provenance, strategy)
    for key in ("aligner", "tree_builder"):
        binary = meta[key]
        if (binary not in tools or binary != provenance["tools"][key]["path"]
                or tools[binary] != digest(Path(binary))):
            raise ValueError("Different aligner or tree builder")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive", "build", "screen", "dest"):
        p.add_argument(arg, type=Path)
    p.add_argument("--read", action="store_true")
    args = p.parse_args()
    screen, dest = args.screen.resolve(), args.dest.resolve()
    ref = read(screen/"manifest.json")
    policy, tools = ref["trial"]["name"], ref["trial"]["tools"]
    cores = len(ref["cpus"])
    pin_cores(1 if args.read else cores)
    source, hashes = inputs(args.archive.resolve(), len(ref["inputs"]))
    if hashes != ref["inputs"] or any(digest(screen/"input"/k) != v for k,v in hashes.items()):
        raise ValueError("Changed screened input")
    build = args.build.resolve()
    cmd = command_for("new-phy", dest, sys.executable, "mafft", gene_strategy=POLICIES[policy])
    cmd[cmd.index("-c")+1] = str(cores)
    code = files_in(build/"orthohmm")
    if not code or "orthohmm.py" not in code:
        raise ValueError("Expected application checkout")
    receipt = dict(command=cmd, code=code, screen=digest(screen/"manifest.json"),
                   inputs=hashes, tools=tools, policy=policy)
    if not args.read:
        dest.mkdir()
        for sub in ("input", "out"):
            (dest/sub).mkdir()
        for name in hashes:
            shutil.copyfile(source/name, dest/"input"/name)
        save(dest/"pilot.json", receipt)
        env = dict(os.environ, PYTHONPATH=str(build), CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="4",
                   OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="4",
                   PYTHONHASHSEED="0", NUMPY_MADVISE_HUGEPAGE="0")
        with (dest/"native.log").open("x") as log:
            subprocess.run(cmd, env=env, cwd=dest, stdout=log, stderr=subprocess.STDOUT, check=True)
    if (read(dest/"pilot.json") != receipt or code != files_in(build/"orthohmm")
            or hashes != {f.name:digest(f) for f in (dest/"input").iterdir()}):
        raise ValueError("Changed application or inputs")
    verify_settings(read(dest/"metrics.json"),
                    read(dest/"out/orthohmm_phylogeny/provenance_manifest.json"), policy, cores, tools)
    actual, expected = (validate(path, "new-phy") for path in (dest, screen))
    times = actual.pop("stages_wall_s")
    expected.pop("stages_wall_s")
    if actual != expected:
        raise ValueError("Different scientific products: " + str([k for k in actual if actual[k] != expected[k]]))
    if not args.read:
        save(dest/"validated.json", actual)
    if actual != read(dest/"validated.json"):
        raise ValueError("Readback differs")
    print(policy, actual["file_count"], actual["scientific_files"], times)


if __name__ == "__main__":
    main()
