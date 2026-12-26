"""R545: reconstruct both tree assignments on every independent HMM context."""
import os
import sys

import numpy as np

import context_tree as ct
from common import REC, digest, read, timed, write
from panel import rows
from reference import contains
from report import table
from root_challenge_trees import calls, check_prior

gc, pp = ct.scope.gc, ct.pp


def source_state(groups, prior, ctx, roots, keys, tags):
    n = len(groups)
    counts = check_prior(groups, prior)
    a, b = np.divmod(keys, n)
    if (len(tags) != len(keys) or np.any(np.diff(keys) <= 0) or np.any(a >= b)
            or np.any(b >= n) or np.any(a < 0)
            or np.any(roots[a] != roots[b]) or np.any((tags & 3) == 0)
            or np.any((tags >> 2) & ~(tags & 3)) or np.any(tags > 15)):
        raise ValueError("Unverified native proposals")
    selected = np.isin(ctx["regime"][ctx["block"]], [1,2])
    intact = selected & ctx["intact"] & gc.stable(roots, groups)
    cross = groups[a] != groups[b]
    if np.any(~selected[a] | ~selected[b]) or np.any(ctx["block"][a] != ctx["block"][b]):
        raise ValueError("Crossing context")
    # A source with zero native calls has no threatened pairs.
    good = (~cross) & ((tags & 3) == 3) & contains(prior, keys)
    retained = np.bincount(groups[a[good]], minlength=len(counts))
    if np.any(retained > counts):
        raise ValueError("Excess kept pairs")
    mask = cross & intact[a] & intact[b]
    return dict(roots=roots, intact=intact, protected=(intact & (counts == retained)[groups]),
                prior=counts, retained=retained, keys=keys[mask], tags=tags[mask])


def read_run(d, folder, tree, config, species, settings, ctx, part):
    index, records = ct.roster(ctx, part)
    manifest = read(folder/"verified.json")
    if (manifest["dataset"] != d.name or manifest["settings"] != settings or
            manifest["part"] != part or manifest["trees"] != len(index)
            or read(folder/"inputs.json") != dict(settings=settings, indices=index)
            or any(digest(folder/k) != v for k,v in manifest["files"].items())):
        raise ValueError("Wrong tree or stale context")
    names = list(d.ids)
    saved = dict(np.load(folder/"global.npz"))
    roster = list(rows(folder/"products.tsv"))
    family = np.full(d.n, -1, np.int32)
    roots = np.arange(d.n, dtype=np.int32)
    records_out, proposed, flags = [], [], []
    for i, (b, (genes, _), product) in enumerate(zip(index,records,roster,strict=True)):
        label = f"Family{i:07d}"
        raw = folder/"gene_trees"/(label+".raw.nwk")
        if (int(product["index"]) != i or int(product["block"]) != b or digest(raw) != product["raw"] or
                digest(folder/"alignments"/(label+".faa")) != product["alignment"] or
                digest(folder/"candidate_fastas"/(label+".faa")) != product["inputs"]):
            raise ValueError("Changed tree files")
        labels = tuple(sorted(names[j] for j in genes))
        args = raw.read_text(), label, labels, tree.tree, {k:species[k] for k in labels}, config, True, False
        _, first = pp._choose_reconciliation(*args, None)
        _, other = pp._choose_reconciliation(*args, ())
        owners, ref = ct.ft.encode(d.ids, genes, d.sp, first)
        alternative, guarded = ct.ft.encode(d.ids, genes, d.sp, other)
        if (not np.array_equal(owners, alternative) or
                any(ctx["block"][g] != b or family[g] >= 0 for g in genes)):
            raise ValueError("Differing partition")
        keys, tags = calls(np.sort(ref), np.sort(guarded))
        if (np.count_nonzero(tags & 1) != len(ref) or np.count_nonzero(tags & 2) != len(guarded)):
            raise ValueError("Multiple assignments")
        proposed.append(keys)
        flags.append(tags)
        family[list(genes)] = i
        roots[list(genes)] = owners
        records_out.append(dict(part=part, block=b, regime=int(ctx["regime"][b]), genes=len(genes),
              roots=len(np.unique(owners)), reference=len(ref), protected=len(guarded),
              both=np.count_nonzero((tags & 3) == 3), choice=other.root_choice))
        if i and i % 200 == 0:
            print(part, i, len(index), flush=True)
    keys, tags = merge(proposed, flags)
    guarded = (tags & 2) > 0
    if (not np.array_equal(keys[guarded], saved["keys"]) or
            not np.array_equal((tags[guarded] & 8) > 0, saved["high"]) or
            not np.array_equal(family, saved["family"]) or not np.all(saved["tree"]) or
            not np.array_equal(roots, saved["roots"])):
        raise ValueError("Unreproduced native predictions")
    return records_out, roots, family >= 0, keys, tags


def merge(parts, bits):
    keys = np.concatenate(parts)
    order = np.argsort(keys)
    if np.any(np.diff(keys[order]) <= 0):
        raise ValueError("Duplicate pair in contexts")
    return keys[order], np.concatenate(bits)[order]

def run(ds, dest, rest):
    ct.ft.validate()
    dest.mkdir()
    clock = {}
    with timed(clock, "input"):
        d = ct.scope.ContextInput(ds)
        ctx, old, stamp = ct.load_roster(d)
        tree, config, _, species, settings = ct.setup(d, stamp)
        seen = np.zeros(d.n, bool)
        roots = np.arange(d.n, dtype=np.int32)
        proposed, flags, families, sources = [], [], [], {}
    for label, part in [("R544b", "pilot"), (rest, "rest")]:
        with timed(clock, part):
            folder = REC/f"results/{label}-{ds}"
            records, owner, used, keys, tags = read_run(d, folder, tree, config, species, settings, ctx, part)
            if np.any(seen & used):
                raise ValueError("Overlapping validation strata")
            seen |= used
            roots[used] = owner[used]
            proposed.append(keys)
            flags.append(tags)
            families.extend(records)
            sources[label] = digest(folder/"verified.json")
    with timed(clock, "project"):
        if not np.array_equal(seen, np.isin(ctx["regime"][ctx["block"]], [1,2])):
            raise ValueError("Missing contexts")
        keys, tags = merge(proposed, flags)
        groups, prior = old["groups"], old["keys"]
        state = source_state(groups, prior, ctx, roots, keys, tags)
        np.savez_compressed(dest/"state.npz", **state)
        a, b = np.divmod(state["keys"], d.n)
        if np.any(d.sp[a] == d.sp[b]) or contains(prior, state["keys"]).any():
            raise ValueError("Illegal addition")
        counts = []
        for reg in (1,2):
            active = (ctx["regime"][ctx["block"]] == reg)
            support = active & ctx["intact"]
            ids = np.unique(groups[support])
            h = active[a]
            counts.append(dict(regime=reg, contexts=int((ctx["regime"] == reg).sum()),
                    complete_sources=len(ids), genes=int(support.sum()),
                    prior=int(state["prior"][ids].sum()), retained=int(state["retained"][ids].sum()),
                    stable=len(np.unique(groups[active & state["intact"]])),
                    protected=len(np.unique(groups[active & state["protected"]])),
                    cross=int(h.sum()), both=int(((state["tags"][h] & 3) == 3).sum()),
                    high=int((state["tags"][h] == 15).sum())))
        print(counts, flush=True)
        table(dest/"counts.tsv", counts)
        table(dest/"families.tsv", families)
    ct.ft.validate()
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], clock=clock,
          roster=stamp, trees=sources, code=digest(__file__),
          files={f.name:digest(f) for f in dest.iterdir()}))


if __name__ == "__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2], sys.argv[3])
