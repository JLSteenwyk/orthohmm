"""Project complementary candidates onto the reconciled roots, not the tree nodes."""
from dataclasses import dataclass
from itertools import combinations

import numpy as np

from .family_recovery import RecoveryPlan, partition


@dataclass
class RootProjection:
    roots: list
    parent: dict
    events: dict
    added_pairs: list
    audit: list


@dataclass
class PhylogenyRecovery:
    plan: RecoveryPlan
    gene_ids: dict[str, int]

    def project(self, outcomes):
        """Keep all within-tree pair decisions, adding only cross-family calls."""
        original = [(out.family_id, group) for out in outcomes for group in out.root_groups]
        if not original:
            return RootProjection([], {}, {}, [], [])
        ids = self.gene_ids
        labels = partition(([ids[g] for g in group] for _, group in original), len(ids))
        new, copies = self.plan.recover(labels)
        first = np.fromiter((ids[group[0]] for _, group in original), np.int32)
        assignment = new[first]
        if not np.array_equal(assignment[labels], new):
            raise ValueError("Recovery split a reconciled root")
        multiple = np.bincount(assignment)[assignment] > 1
        combined = {}
        for i in np.flatnonzero(multiple):
            combined.setdefault(assignment[i], []).append(i)
        parents, events = {}, {}
        roots, pairs, audit = [], [], []
        for i, source in enumerate(original):
            if not multiple[i]:
                roots.append(source)
                continue
            family = combined[assignment[i]]
            if family[0] != i:
                continue
            name = f"Recovery{len(events):07d}"
            event = "hmm_island" if copies[first[i]] else "hmm_complement"
            events[name] = event
            genes = []
            for j in family:
                old, part = original[j]
                if old in parents:
                    raise ValueError("Recovery joined a split candidate")
                parents[old] = name
                genes.extend(part)
                audit.append((name, event, old, ",".join(part)))
            roots.append((name, tuple(sorted(genes))))
            for left, right in combinations(family, 2):
                for a in original[left][1]:
                    for b in original[right][1]:
                        pairs.append((min(a, b), max(a, b), "medium"))
        return RootProjection(roots, parents, events, pairs, audit)
