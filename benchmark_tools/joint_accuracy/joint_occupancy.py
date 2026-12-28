"""Taxon detection proxy. Only observed genes, species and input groups."""
from collections import Counter, defaultdict
import math


def occupancy(groups, owners):
    """Count single-copy anchors using only the OTHER taxa for eligibility."""
    if set(groups)!=set(owners):
        raise ValueError("Missing gene assignments")
    counts = defaultdict(Counter)
    taxa = sorted(set(owners.values()))
    if len(taxa)<4:
        raise ValueError("Not enough taxa for a detection proxy")
    threshold = math.ceil(.65*(len(taxa)-1))
    for g,sp in owners.items():
        counts[groups[g]][sp]+=1
    anchors = {t:{} for t in taxa}
    for group,row in counts.items():
        if len(row)<threshold:
            continue
        duplicates = {t for t,n in row.items() if n>1}
        if len(duplicates)>1:
            continue
        for taxon in taxa:
            if len(row)-(taxon in row) >= threshold and not duplicates-{taxon}:
                anchors[taxon][group] = int(taxon in row)
    return anchors


def propensity(row, exclude=()):
    """Smoothed presence estimate; always exclude focal groups when predicting."""
    skip = set(exclude)
    n = hits = 0
    for group,value in row.items():
        if group not in skip:
            n+=1
            hits+=value
    return n, hits, (hits+.5)/(n+1) if n else None
