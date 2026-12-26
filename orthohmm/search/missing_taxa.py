"""Bounded second search for representatives of incomplete sequence families."""
import numpy as np

from . import engine, prefilter, secondary
from .sequences import SpeciesSequences

# At most this many proposals per batch (unless a single proteome is larger).
_MAX_PROPOSALS = 1 << 22


def _database(store, gene_ids, species):
    ids, sequences = [], []
    seen = set()
    for batch in store.species.values():
        if not batch.num_sequences:
            continue
        rows = np.fromiter((gene_ids[name] for name in batch.ids), np.int32)
        taxon = int(species[rows[0]])
        if np.any(species[rows] != taxon) or taxon in seen:
            raise ValueError("Expected one proteome per taxon")
        seen.add(taxon)
        ids.append(rows)
        sequences.append((batch, taxon))
    if not ids:
        raise ValueError("Empty target database")
    ids = np.concatenate(ids)
    if len(ids) != len(species) or not np.all(np.bincount(ids, minlength=len(species)) == 1):
        raise ValueError("Primary and recovery gene identifiers disagree")
    flat = np.concatenate([batch.flat_sequences for batch, _ in sequences])
    lengths = np.concatenate([batch.lengths for batch, _ in sequences])
    sizes = np.repeat([len(batch.flat_sequences) for batch, _ in sequences],
                      [batch.num_sequences for batch, _ in sequences])
    db = SpeciesSequences("all", range(len(ids)), flat,
                          np.cumsum(lengths, dtype=np.int64) - lengths, lengths)
    return sequences, ids, db, sizes


def _score(query, db, matrix, threads, sizes, candidates):
    # Store one CSR row per representative; the engine can now reuse a profile
    # across proteomes. Never pool their database sizes for the E-value gate.
    mask = candidates >= 0
    starts = np.empty(len(candidates) + 1, np.int64)
    starts[0] = 0
    starts[1:] = np.cumsum(np.count_nonzero(mask, axis=1))
    return engine._score_candidates(
        query, db, candidates[mask], starts, engine.get_matrix(matrix),
        engine.get_background_freqs(matrix), *engine.get_ka_params(matrix),
        64, threads, use_gpu=False, database_sizes=sizes,
    )


def search(store, gene_ids, species, genes, masks, matrix, threshold, threads):
    """Return significant HMM hits in global gene IDs and a count of tested candidates."""
    if not len(genes):
        return (np.empty(0, np.int32), np.empty(0, np.int32), np.empty(0)), 0
    targets, ids, db, sizes = _database(store, gene_ids, species)
    rows = np.empty(len(ids), np.int32)
    rows[ids] = np.arange(len(ids), dtype=np.int32)
    subset = rows[genes]
    lengths = db.lengths[subset]
    flat = secondary._gather(db.flat_sequences, db.offsets[subset], lengths)
    query = SpeciesSequences("representatives", range(len(genes)), flat,
                             np.cumsum(lengths, dtype=np.int64) - lengths, lengths)
    reduced = prefilter._remap_flat(flat, prefilter.REDUCED_ALPHA, len(flat))
    width = max(1, _MAX_PROPOSALS // len(genes))
    tested = base = 0
    pieces = []
    for start in range(0, len(targets), width):
        block = targets[start:start + width]
        pending = np.full((len(genes), len(block)), -1, np.int32)
        for j, (target, taxon) in enumerate(block):
            bit = np.uint64(1) << np.uint64(taxon % 64)
            active = np.flatnonzero((masks[:, taxon // 64] & bit) == 0)
            part = SpeciesSequences("missing", range(len(active)), flat,
                                    query.offsets[active], lengths[active])
            chosen = secondary.coherent_targets(part, target, threads, reduced_codes=reduced)
            found = chosen >= 0
            pending[active[found], j] = chosen[found] + base
            base += target.num_sequences
        result = _score(query, db, matrix, threads, sizes, pending)
        tested += result.candidate_count
        sig = result.evalues < threshold
        pieces.append((genes[result.query_indices[sig]],
                       ids[result.target_indices[sig]], result.scores[sig]))
    return tuple(np.concatenate(p) for p in zip(*pieces)), tested
