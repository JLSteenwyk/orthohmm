"""One fresh, uninstrumented production CLI per Slurm allocation on bizon."""
import argparse
import fcntl
import json
import math
import os
from pathlib import Path
import platform
import shutil
import socket
import subprocess
import sys
import time

from profile_cli import digest, inputs, pin_cores
from panel_check import validate


METHODS = ("base-seq", "base-phy", "new-seq", "new-phy", "of-seq", "of-phy")
MEMORY = 128 * 1024**3
CORES = 32


def save(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, sort_keys=True)


def scope():
    job = os.environ["SLURM_JOB_ID"]
    if socket.gethostname().split(".")[0] != "bizon":
        raise RuntimeError("Wrong timing host")
    mount = Path("/sys/fs/cgroup")
    task = mount / Path("/proc/self/cgroup").read_text().strip().split("::/")[1]
    group, = [p for p in task.parents if p.name == "job_" + job]
    if int((group/"memory.max").read_text()) != MEMORY:
        raise RuntimeError("Wrong memory limit")
    return task, group


def siblings(cpus, root=Path("/sys/devices/system/cpu")):
    # Linux exposes a comma-separated hexadecimal mask in high-to-low order.
    result = set()
    for cpu in cpus:
        path = root/f"cpu{cpu}"/"topology/thread_siblings"
        mask = int(path.read_text().strip().replace(",", ""), 16)
        peers = {i for i in range(mask.bit_length()) if mask & (1 << i)}
        if peers.intersection(cpus) != {cpu} or result.intersection(peers):
            raise ValueError("Invalid or overlapping physical core allocation")
        result.update(peers - {cpu})
    return result


def host_busy(peers, path=Path("/proc/stat")):
    def busy(line):
        ticks = list(map(int, line.split()[1:9]))
        return sum(ticks)-ticks[3]-ticks[4]
    total_peers = 0
    remaining = set(peers)
    with path.open() as f:
        total = busy(f.readline())
        for line in f:
            if not line.startswith("cpu") or not remaining:
                break
            cpu = int(line.split(maxsplit=1)[0][3:])
            if cpu in remaining:
                total_peers += busy(line)
                remaining.remove(cpu)
    if remaining:
        raise RuntimeError("Missing sibling CPU counters")
    hz = os.sysconf("SC_CLK_TCK")
    return total/hz, total_peers/hz


def counters(path):
    return {k: int(v) for k, v in (line.split() for line in path.read_text().splitlines())}


def sample(task, cpus, peers):
    rss = 0
    pids = (task/"cgroup.procs").read_text().split()
    escaped = []
    for pid in pids:
        proc = Path("/proc") / pid
        try:
            for t in (proc/"task").iterdir():
                try:
                    if not os.sched_getaffinity(int(t.name)).issubset(cpus):
                        escaped.append(int(t.name))
                except ProcessLookupError:
                    continue
            rss += int((proc/"statm").read_text().split()[1])
        except (FileNotFoundError, ProcessLookupError):
            continue
    busy, sibling_busy = host_busy(peers)
    return dict(t=time.monotonic(), busy=busy, sibling_busy=sibling_busy,
                cpu=counters(task/"cpu.stat")["usage_usec"]/1e6,
                processes=len(pids), escaped=escaped, rss=rss*os.sysconf("SC_PAGE_SIZE"),
                anon=counters(task/"memory.stat")["anon"], load=os.getloadavg())


def measure(root, command, env, task, group, cpus, peers):
    with (root/"native.log").open("xb") as log, (root/"samples.jsonl").open("x") as stream:
        first = sample(task, cpus, peers)
        points = [first]
        print(json.dumps(first), file=stream, flush=True)
        if first["escaped"] or first["processes"] != 1:
            raise RuntimeError("Expected a single pinned launcher; use exec in the Slurm job")
        cpu0 = time.process_time()
        start = time.monotonic()
        with subprocess.Popen(command, cwd=root, stdout=log, stderr=subprocess.STDOUT, env=env) as child:
            while True:
                try:
                    status = child.wait(timeout=1.)
                    break
                except subprocess.TimeoutExpired:
                    point = sample(task, cpus, peers)
                    print(json.dumps(point), file=stream, flush=True)
                    points.append(point)
        stop = time.monotonic()
        cpu1 = time.process_time()
        last = sample(task, cpus, peers)
        print(json.dumps(last), file=stream)
        points.append(last)
    clocks = dict(start=start, stop=stop, observer_start=cpu0, observer_stop=cpu1)
    save(root/"clocks.json", clocks)
    return dict(exit=status, **resources(points, clocks),
                samples_sha256=digest(root/"samples.jsonl"),
                task_memory_peak_bytes=int((task/"memory.peak").read_text()),
                oom_kills=counters(group/"memory.events")["oom_kill"])


def resources(points, clocks):
    if len(points) < 2 or not all(math.isfinite(v) for v in clocks.values()):
        raise ValueError("Missing samples or invalid clocks")
    first, last = points[0], points[-1]
    for p in points:
        if any(not math.isfinite(p[k]) or p[k] < 0
               for k in ("t", "cpu", "rss", "anon", "busy", "sibling_busy")):
            raise ValueError("Invalid resource sample")
    if (not first["t"] <= clocks["start"] < clocks["stop"] <= last["t"]
            or any(a["t"] >= b["t"] or a["cpu"] > b["cpu"] for a,b in zip(points,points[1:]))):
        raise ValueError("Invalid resource interval")
    cpu = last["cpu"]-first["cpu"]
    observer = clocks["observer_stop"]-clocks["observer_start"]
    if not 0 <= observer < cpu:
        raise ValueError("Invalid monitor CPU time")
    wall = clocks["stop"]-clocks["start"]
    return dict(wall_s=wall, cpu_s=cpu-observer, monitor_cpu_s=observer,
                utilization=(cpu-observer)/wall/CORES,
                other_busy_cores=(last["busy"]-first["busy"]-cpu)/(last["t"]-first["t"]),
                busy_siblings=(last["sibling_busy"]-first["sibling_busy"])/(last["t"]-first["t"]),
                peak_anon_bytes=max(p["anon"] for p in points),
                peak_rss_bytes=max(p["rss"] for p in points),
                affinity_violations=sum(len(p["escaped"]) for p in points))


def command_for(method, root, executable, aligner, *, gene_strategy="auto"):
    if gene_strategy != "auto" and (
            gene_strategy != "retree2" or method != "new-phy" or aligner != "mafft"):
        raise ValueError("Only optimized MAFFT phylogeny can change gene strategy")
    source, out = str(root/"input"), str(root/"out")
    if method.startswith("of-"):
        cmd = [str(executable), "-f", source, "-t", "32", "-a", "32", "-S", "diamond", "-o", out]
        if method == "of-seq":
            cmd.extend(["-og", "--no-fix-files"])
        return cmd
    cmd = [str(executable), "-m", "orthohmm", source, "-o", out, "-c", "32",
           "--threads_per_worker", "4", "--accuracy_profile", "high_sensitivity",
           "--search_result_order", "canonical", "--clustering", "leiden",
           "--cpm_resolution", "0.1", "--stop", "infer", "--metrics_json", str(root/"metrics.json")]
    if method.endswith("-phy"):
        cmd += ["--phylogeny", "reconcile", "--species_tree_mode", "infer",
                "--aligner", aligner, "--tree_builder", "FastTree",
                "--phylogeny_candidates", "satellite_v2", "--phylogeny_root_rule",
                "species_overlap", "--phylogeny_pair_rule", "positive_paralogy",
                "--species_tree_rooting", "min_variance"]
        if gene_strategy != "auto":
            cmd.extend(["--mafft_gene_strategy", gene_strategy])
    return cmd


def check_alignment_policy(meta, tree, strategy):
    if strategy not in {"auto", "retree2"} or meta.get("mafft_gene_strategy", "auto") != strategy:
        raise ValueError("Different effective MAFFT gene strategy")
    aligner = tree["tools"]["aligner"]
    if strategy == "auto" and "mafft_gene_strategy" not in meta:
        # Frozen reference predates per-role provenance.
        if "gene_alignment_mode" not in aligner and "marker_alignment_mode" not in aligner:
            return
    auto = "auto_single_thread_anysymbol"
    gene = "retree2_maxiterate2_single_thread_anysymbol" if strategy == "retree2" else auto
    if strategy == "auto" and Path(aligner["path"]).name.lower() == "famsa":
        if aligner.get("gene_alignment_mode") == aligner.get("marker_alignment_mode") == "famsa_single_thread":
            return
    if (aligner.get("gene_alignment_mode") != gene or aligner.get("marker_alignment_mode") != auto
            or "mafft" not in Path(aligner["path"]).name.lower()):
        raise ValueError("Wrong gene or marker alignment strategy")


def check_timing_settings(root, manifest):
    """Verify effective production settings, not just requested CLI flags."""
    check_cli_settings(root, manifest, CORES)


def check_cli_settings(root, manifest, cores, *, marker_failure=False):
    """Share production checks with the four-core simulation panel."""
    method = manifest["method"]
    if method.startswith("of-"):
        return  # of_check verifies the actual pipeline in the OrthoFinder log.

    def require(record, **expected):
        for key, value in expected.items():
            if key not in record or record[key] != value:
                raise ValueError(f"{root}: unexpected timing setting {key}")

    meta = json.loads((root/"metrics.json").read_text())["metadata"]
    require(meta, cpu_budget=cores, search_total_threads=cores,
            search_threads_per_worker=4, search_workers=cores//4,
            search_mode="builtin", search_result_order="canonical",
            accuracy_profile="high_sensitivity", search_candidate_policy="single",
            search_kmer_k=4, search_min_total_hits=4, search_max_candidates_per_query=100,
            evalue_threshold=1e-4, substitution_matrix="BLOSUM62",
            clustering="leiden", cpm_resolution=0.1, leiden_seed=4,
            profile_alignment_policy="off", profile_projection_policy="legacy",
            profile_sequence_weighting="none", singleton_tie_policy="first_hit")
    if not method.endswith("-phy"):
        return
    require(meta, phylogeny="reconcile", phylogeny_candidates="satellite_v2",
            satellite_membership_rule="high_confidence_pair", species_tree=None,
            species_tree_mode="infer", species_tree_rooting="min_variance",
            phylogeny_root_rule="species_overlap", phylogeny_pair_rule="positive_paralogy",
            gene_tree_support_mode="legacy")
    strategy = manifest.get("gene_strategy", "auto")
    if strategy != "auto" and method != "new-phy":
        raise ValueError("Unexpected reference gene strategy")
    if marker_failure:
        if meta.get("mafft_gene_strategy", "auto") != strategy:
            raise ValueError("Different effective strategy before species tree failure")
        return
    tree = json.loads((root/"out/orthohmm_phylogeny/provenance_manifest.json").read_text())
    check_alignment_policy(meta, tree, strategy)
    require(tree, cpu_budget=cores, mode=meta["phylogeny"],
            species_tree_mode=meta["species_tree_mode"], species_tree_rooting=meta["species_tree_rooting"],
            species_tree_source="internally_inferred_from_orthohmm_single_copy_families",
            root_duplication_rule=meta["phylogeny_root_rule"],
            pair_orthology_rule=meta["phylogeny_pair_rule"],
            gene_tree_support_mode=meta["gene_tree_support_mode"])
    for role in ("aligner", "tree_builder"):
        path = meta[role]
        if path not in manifest["tools"] or tree["tools"][role]["path"] != path:
            raise ValueError(f"{root}: unverified {role} executable")


def files_in(directory):
    return {str(p.relative_to(directory)): digest(p) for p in sorted(directory.rglob("*"))
            if p.is_file() and (p.suffix in (".py", ".so", ".json") or "bin" in p.parts)}


def check_leiden(prefix, env, expected, root):
    if files_in(prefix/"leidenalg") != expected:
        raise ValueError("Changed local Leiden package")
    probe = ("import json,igraph,leidenalg,orthohmm;"
             "print(json.dumps([orthohmm.__file__,leidenalg._c_leiden.__file__,"
             "leidenalg.__version__,igraph.__version__,igraph.__igraph_version__]))")
    app, lib, *versions = json.loads(subprocess.check_output(
        [sys.executable, "-c", probe], env=env, cwd=root, text=True))
    if (Path(app).parent != prefix/"orthohmm" or Path(lib).parent != prefix/"leidenalg"
            or versions != ["0.11.0", "1.0.0", "1.0.0"] or digest(Path(lib)) != expected[Path(lib).name]):
        raise ValueError("Unexpected OrthoHMM or Leiden runtime")
    return dict(extension=lib, sha256=expected[Path(lib).name], versions=versions)


def run(args):
    root = args.dest.resolve()
    task, group = scope()
    cpus = pin_cores(CORES)
    peers = siblings(cpus)
    if len(peers) != CORES:
        raise RuntimeError("Expected one SMT sibling per selected core on bizon")
    source, expected = inputs(args.archive.resolve(), args.size)
    root.mkdir()
    for subdir in ("input", "tmp", "cache"):
        (root/subdir).mkdir()
    for name in sorted(expected):
        shutil.copyfile(source/name, root/"input"/name)
    if {p.name: digest(p) for p in (root/"input").iterdir()} != expected:
        raise ValueError("Staging changed input")
    env = dict(CUDA_VISIBLE_DEVICES="", NUMPY_MADVISE_HUGEPAGE="0", PYTHONHASHSEED="0",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMBA_NUM_THREADS="4", NUMBA_CACHE_DIR=str(root/"cache"), TMPDIR=str(root/"tmp"),
               PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    prefix = args.prefix.resolve()
    aligner = "mafft" if not args.famsa or args.method != "new-phy" else str(args.famsa.resolve())
    if args.method.startswith("of-"):
        executable = prefix/"bin/orthofinder"
        package, = prefix.glob("lib/python*/site-packages/orthofinder")
        env.update(PATH=f"{package}/bin:{prefix}/bin:/usr/bin:/bin", PYTHONPATH="")
    else:
        executable = Path(sys.executable)
        package = prefix/"orthohmm"
        (root/"out").mkdir()
        env.update(OMP_NUM_THREADS="4", PYTHONPATH=str(prefix), PATH=os.environ["PATH"])
    code = files_in(package)
    if not code:
        raise ValueError("Missing package")
    command = command_for(args.method, root, executable, aligner, gene_strategy=args.gene_strategy)
    tools = {str(executable): digest(executable)}
    if not args.method.startswith("of-") and args.method.endswith("-phy"):
        for tool in (aligner, "FastTree"):
            path = shutil.which(tool, path=env["PATH"])
            tools[path] = digest(Path(path))
    manifest = dict(method=args.method, size=args.size, job=os.environ["SLURM_JOB_ID"],
                    diagnostic=args.diagnostic, host=socket.gethostname(), cpus=cpus,
                    gene_strategy=args.gene_strategy,
                    sibling_cpus=sorted(peers),
                    cpu_model=next(line.split(": ")[-1] for line in Path("/proc/cpuinfo").read_text().splitlines()
                                   if line.startswith("model name")),
                    kernel=platform.release(), memory_limit=MEMORY, command=command,
                    inputs=expected, package=str(package), code=code, tools=tools, environment=env,
                    task=str(task), launch_time=time.time(), runner=digest(Path(__file__)))
    child_env = {**os.environ, **env}
    if getattr(args, "frozen_leiden", None) and args.method.startswith("new-"):
        manifest["leiden"] = check_leiden(prefix, child_env, args.frozen_leiden, root)
    save(root/"manifest.json", manifest)
    result = measure(root, command, child_env, task, group, set(cpus), peers)
    save(root/"resources.json", result)
    print(result, flush=True)
    if result["exit"] or result["oom_kills"] or result["affinity_violations"]:
        raise RuntimeError("Invalid exit or resource use")
    if {p.name: digest(p) for p in (root/"input").iterdir()} != expected:
        raise ValueError("CLI changed input")
    if files_in(package) != code or any(digest(Path(k)) != v for k, v in tools.items()):
        raise ValueError("Program changed during timing")
    if "leiden" in manifest and files_in(prefix/"leidenalg") != args.frozen_leiden:
        raise ValueError("Leiden changed during timing")
    evidence = validate(root, args.method)
    check_timing_settings(root, manifest)
    save(root/"validation.json", evidence)
    print(evidence, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("prefix", type=Path)
    p.add_argument("method", choices=METHODS)
    p.add_argument("size", type=int, choices=(3, 4, 8, 12))
    p.add_argument("--famsa", type=Path)
    p.add_argument("--gene-strategy", choices=("auto", "retree2"), default="auto")
    p.add_argument("--diagnostic", action="store_true")
    args = p.parse_args()
    if args.size == 3 and not args.diagnostic:
        p.error("Bacterial runs must be diagnostic")
    with (args.dest.resolve().parent/".timing.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args)
