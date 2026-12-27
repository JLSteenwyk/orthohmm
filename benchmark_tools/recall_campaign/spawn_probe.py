"""R768d. Keep research imports out of the workers' entry point."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
from pathlib import Path
import sys


def worker():
    from orthohmm import recovery_pipeline as pipeline
    from orthohmm.search import profile_expansion as expand
    return [Path(x.__file__).resolve() for x in (pipeline,expand)]


def run(name):
    import downstream_probe as downstream
    from common import REC,read
    # Some historical benchmark readers prepend old repository paths when
    # imported. Restore the frozen package first, also for Python spawn.
    build = REC/read(REC/"release01.json")["build"]
    sys.path.insert(0,str(build))
    expected = [build/"orthohmm"/x for x in ("recovery_pipeline.py","search/profile_expansion.py")]
    with ProcessPoolExecutor(1,mp_context=multiprocessing.get_context("spawn")) as pool:
        if worker()!=expected or pool.submit(worker).result()!=expected:
            raise ValueError("Unexpected parent or child package")
    print("Frozen launch verified:",expected,flush=True)
    if name!="preflight":
        downstream.run(name)


if __name__=="__main__":
    run(sys.argv[1])
