"""Compare native center-star projections to an independent frozen build."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np

from pssm_trial import get_matrix, load_reference, msa_profile, pin_cores


def families(count):
    rng = np.random.default_rng(20261221)
    alphabet = list("ACDEFGHIKLMNPQRSTVWYX")
    for index in range(count):
        base = list(rng.choice(alphabet, int(rng.integers(8, 200))))
        family = []
        for _ in range(int(rng.integers(2, 12))):
            row = base[:]
            for _ in range(5):
                at = int(rng.integers(len(row)+1))
                size = int(rng.integers(1, 10))
                if rng.random() < .5:
                    row[at:at] = list(rng.choice(alphabet, size))
                else:
                    del row[at:at+size]
            family.append("".join(row) or "X")
        yield index, family


def align(module, data, matrix, policy, band):
    try:
        value = module.center_star_msa(data, matrix, projection_policy=policy,
                                      band_width=band, gap_open=-12, gap_extend=-3)
    except ValueError as exc:
        if str(exc) != "Center-star projection changed source residues":
            raise
        return "rejected", str(exc)
    return ("missing" if value is None else "aligned"), value


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("--count", type=int, default=1000)
    args = p.parse_args()
    pin_cores(1)
    ref = load_reference(args.reference)
    matrix = get_matrix("BLOSUM62")
    results = hashlib.sha256()
    counts = Counter()
    for i, data in families(args.count):
        for policy in ("legacy", "residue_preserving"):
            for band in (0, 4, 32):
                pair = [align(m, data, matrix, policy, band) for m in (ref, msa_profile)]
                if pair[0] != pair[1]:
                    raise ValueError(f"Changed projection {policy}, band {band}, index {i}")
                results.update(json.dumps(pair[0]).encode())
                counts[policy, band, pair[0][0]] += 1
    print(dict(counts), results.hexdigest())


if __name__ == "__main__":
    main()
