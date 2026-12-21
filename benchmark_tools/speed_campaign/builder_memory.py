"""Isolated memory check for expansion worker imports (not CLI timing)."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from panel_run import counters, save
from profile_cli import digest, pin_cores


def anonymous(task):
    return counters(task/"memory.stat")["anon"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("profile", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("baseline", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("--cores", type=int, default=16)
    args = p.parse_args()
    if args.baseline.samefile(args.candidate):
        raise ValueError("Need distinct builds")
    cpus = pin_cores(args.cores)
    task = Path("/sys/fs/cgroup")/Path("/proc/self/cgroup").read_text().strip().split("::/")[1]
    job = "job_" + os.environ["SLURM_JOB_ID"]
    if job not in task.parts:
        raise ValueError("Expected job-local cgroup")
    args.out.mkdir()
    save(args.out/"plan.json", dict(cpus=cpus, task=str(task)))
    expected = None
    for i, prefix in enumerate([args.baseline, args.candidate, args.candidate, args.baseline]):
        dest = args.out/str(i)
        env = dict(os.environ, PYTHONPATH=str(prefix.resolve()), OMP_NUM_THREADS=str(args.cores))
        module = prefix/"orthohmm/search/profile_expansion.py"
        cmd = [sys.executable, str(Path(__file__).with_name("expansion_trial.py")),
               str(args.profile), str(dest), "--cores", str(args.cores), "--workers", str(args.cores)]
        samples = []
        with subprocess.Popen(cmd, env=env) as child:
            while True:
                samples.append([time.monotonic(), anonymous(task)])
                try:
                    code = child.wait(timeout=.1)
                    break
                except subprocess.TimeoutExpired:
                    continue
        if code:
            raise subprocess.CalledProcessError(code, cmd)
        result = json.loads((dest/"result.json").read_text())
        if result.pop("source") != digest(module):
            raise ValueError("Wrong expansion build")
        if expected is not None and result != expected:
            raise ValueError("Expansion results changed")
        expected = result
        events = counters(task/"memory.events")
        if events["oom"] or events["oom_kill"]:
            raise ValueError("Out-of-memory event")
        peak = max(x[1] for x in samples)
        save(dest/"anonymous.json", dict(prefix=str(prefix), peak=peak, samples=samples))
        print(i, prefix.name, peak, flush=True)


if __name__ == "__main__":
    main()
