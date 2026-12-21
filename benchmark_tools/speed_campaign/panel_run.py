"""One fresh, uninstrumented production CLI per Slurm allocation on bizon."""
import argparse
import fcntl
import json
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


def host_busy():
    with Path("/proc/stat").open() as f:
        ticks = list(map(int, f.readline().split()[1:9]))
    return (sum(ticks)-ticks[3]-ticks[4])/os.sysconf("SC_CLK_TCK")


def counters(path):
    return {k: int(v) for k, v in (line.split() for line in path.read_text().splitlines())}


def sample(task, cpus):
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
    return dict(t=time.monotonic(), busy=host_busy(), cpu=counters(task/"cpu.stat")["usage_usec"]/1e6,
                processes=len(pids), escaped=escaped, rss=rss*os.sysconf("SC_PAGE_SIZE"),
                anon=counters(task/"memory.stat")["anon"], load=os.getloadavg())


def measure(root, command, env, task, group, cpus):
    with (root/"native.log").open("xb") as log, (root/"samples.jsonl").open("x") as stream:
        first = sample(task, cpus)
        points = [first]
        print(json.dumps(first), file=stream, flush=True)
        cpu0 = time.process_time()
        start = time.monotonic()
        with subprocess.Popen(command, cwd=root, stdout=log, stderr=subprocess.STDOUT, env=env) as child:
            while True:
                try:
                    status = child.wait(timeout=1.)
                    break
                except subprocess.TimeoutExpired:
                    point = sample(task, cpus)
                    print(json.dumps(point), file=stream, flush=True)
                    points.append(point)
        wall = time.monotonic() - start
        observer = time.process_time() - cpu0
        last = sample(task, cpus)
        print(json.dumps(last), file=stream)
        points.append(last)
    cpu = last["cpu"]-first["cpu"]
    return dict(exit=status, wall_s=wall, cpu_s=cpu-observer, monitor_cpu_s=observer,
                utilization=(cpu-observer)/wall/CORES,
                other_busy_cores=(last["busy"]-first["busy"]-cpu)/(last["t"]-first["t"]),
                peak_anon_bytes=max(p["anon"] for p in points),
                peak_rss_bytes=max(p["rss"] for p in points),
                task_memory_peak_bytes=int((task/"memory.peak").read_text()),
                oom_kills=counters(group/"memory.events")["oom_kill"],
                affinity_violations=sum(len(p["escaped"]) for p in points))


def command_for(method, root, executable, aligner):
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
    return cmd


def files_in(directory):
    return {str(p.relative_to(directory)): digest(p) for p in sorted(directory.rglob("*"))
            if p.is_file() and (p.suffix in (".py", ".so", ".json") or "bin" in p.parts)}


def run(args):
    root = args.dest.resolve()
    task, group = scope()
    cpus = pin_cores(CORES)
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
    command = command_for(args.method, root, executable, aligner)
    tools = {str(executable): digest(executable)}
    if not args.method.startswith("of-") and args.method.endswith("-phy"):
        for tool in (aligner, "FastTree"):
            path = shutil.which(tool, path=env["PATH"])
            tools[path] = digest(Path(path))
    manifest = dict(method=args.method, size=args.size, job=os.environ["SLURM_JOB_ID"],
                    diagnostic=args.diagnostic, host=socket.gethostname(), cpus=cpus,
                    cpu_model=next(line.split(": ")[-1] for line in Path("/proc/cpuinfo").read_text().splitlines()
                                   if line.startswith("model name")),
                    kernel=platform.release(), memory_limit=MEMORY, command=command,
                    inputs=expected, package=str(package), code=code, tools=tools, environment=env,
                    task=str(task), launch_time=time.time(), runner=digest(Path(__file__)))
    save(root/"manifest.json", manifest)
    result = measure(root, command, {**os.environ, **env}, task, group, set(cpus))
    save(root/"resources.json", result)
    print(result, flush=True)
    if result["exit"] or result["oom_kills"] or result["affinity_violations"]:
        raise RuntimeError("Invalid exit or resource use")
    if {p.name: digest(p) for p in (root/"input").iterdir()} != expected:
        raise ValueError("CLI changed input")
    if files_in(package) != code or any(digest(Path(k)) != v for k, v in tools.items()):
        raise ValueError("Program changed during timing")
    evidence = validate(root, args.method)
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
    p.add_argument("--diagnostic", action="store_true")
    args = p.parse_args()
    if args.size == 3 and not args.diagnostic:
        p.error("Bacterial runs must be diagnostic")
    with (args.dest.resolve().parent/".timing.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args)
