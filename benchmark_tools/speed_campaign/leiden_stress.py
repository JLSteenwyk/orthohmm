"""Digest fixed CPM cases across two separately installed Leiden builds."""
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from orthohmm.externals import execute_leiden
from orthohmm.helpers import IndexedEdges
from profile_cli import pin_cores


def main():
    pin_cores(1)
    rng = np.random.default_rng(20261222)
    result = hashlib.sha256()
    count = 0
    with TemporaryDirectory() as folder:
        work = Path(folder) / "orthohmm_working_res"
        work.mkdir()
        for n in (4, 17, 64, 257):
            names = [f"gene_{i}" for i in range(n)]
            for m in (0, 1, n, 5*n, 12*n):
                # Preserve two components and an isolated vertex. Include
                # repeated endpoints, loops, exact ties and near ties.
                pairs = rng.integers(0, (n-1)//2, size=(m, 2), dtype=np.int32)
                pairs[::2] += (n-1)//2
                weights = rng.choice([0., .001, .1, np.nextafter(.1, 1.), .5, 1.], m)
                edges = IndexedEdges(names, pairs[:, 0], pairs[:, 1], weights)
                for include in (False, True):
                    for seed in (0, 4, 37):
                        for resolution in (.1, "auto"):
                            path = work / "orthohmm_edges_clustered.txt"
                            path.unlink(missing_ok=True)
                            execute_leiden(resolution, folder, edges, include, seed)
                            output = path.read_bytes()
                            actual = sorted(output.decode().split())
                            expected = names if include else [names[i] for i in np.unique(pairs)]
                            if actual != sorted(expected):
                                raise ValueError("Missing or duplicated genes")
                            result.update(len(output).to_bytes(8, "little"))
                            result.update(output)
                            count += 1
    print(count, result.hexdigest())


if __name__ == "__main__":
    main()
