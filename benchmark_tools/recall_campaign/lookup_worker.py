"""R892. R855 lookup only in missing-taxa scores; keep the R836 observer."""
from hashlib import sha256
import json
from pathlib import Path
import runpy
from unittest.mock import patch

import numpy as np


def profile(species_seqs,sub_matrix,bg_freqs,gap_open=-12,gap_extend=-3):
    flat = species_seqs.flat_sequences
    if flat.dtype!=np.uint8 or sub_matrix.shape!=(20,20) or sub_matrix.dtype!=np.int8:
        raise ValueError("Expected unsigned residues and a signed substitution matrix")
    grid = np.empty((21,20),np.int8)
    grid[:20] = sub_matrix
    grid[20] = 0
    matches = np.take(grid,flat,axis=0,mode="clip")
    close = max(gap_extend+1,-1)
    tr = np.array([0,gap_open,gap_open,close,gap_extend,close,gap_extend],np.int32)
    return matches,np.full(20,-1,np.int8),tr,species_seqs.offsets.copy(),species_seqs.lengths.copy()


def signature(*arrays):
    return [sha256(x).hexdigest() for x in arrays]


def state(query, db, sizes):
    return signature(query.flat_sequences,query.offsets,query.lengths,
                     db.flat_sequences,db.offsets,db.lengths,sizes)


class Check:
    def __init__(self, score, dest):
        self.score = score
        self.dest = dest
        self.initial = None
        self.blocks = 0
        self.expected = {}

    def build(self,seq,matrix,bg):
        key = signature(seq.flat_sequences,seq.lengths,seq.offsets,matrix)
        result = profile(seq,matrix,bg)
        row = dict(sequences=len(seq.lengths),residues=len(seq.flat_sequences),
                   inputs=key,outputs=signature(*result))
        self.pending.append(row)
        return result

    def block(self,query,db,matrix,threads,sizes,candidates):
        from orthohmm.search import engine
        before = state(query,db,sizes)
        if self.initial is None:
            self.initial = before
        self.pending = []
        with patch.object(engine,"build_profiles_batch",self.build):
            result = self.score(query,db,matrix,threads,sizes,candidates)
        after = state(query,db,sizes)
        with (self.dest/f"lookup-{self.blocks}.json").open("x") as f:
            json.dump(dict(before=before,after=after,profiles=self.pending),f,sort_keys=True)
        if not self.pending or before!=self.initial or after!=before:
            raise ValueError("Changed query or target")
        for item in self.pending:
            if self.expected.setdefault(tuple(item["inputs"]),item)!=item:
                raise ValueError("Changed repeated profile")
        self.blocks += 1
        return result


def main():
    from orthohmm.search import missing_taxa as mt
    dest = Path.cwd()
    config = json.loads((dest.parent/"observer.json").read_text())
    source = dest.parent/"stock_capture.py"
    if config["capture"]!=sha256(source.read_bytes()).hexdigest():
        raise ValueError("Observer changed")
    check = Check(mt._score,dest/"trace")
    with patch.object(mt,"_score",check.block):
        runpy.run_path(str(source),run_name="__main__")
    if check.blocks!=5:
        raise ValueError("Missing challenge pass")


if __name__=="__main__":
    main()
