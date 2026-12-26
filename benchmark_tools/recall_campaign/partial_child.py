"""R267 child: isolate the marker-selection intervention from the parent environment."""
import json
from pathlib import Path
import sys

import orthohmm.orthohmm as app
from orthohmm import phylogeny_pipeline as pp


def select(markers,families,owners,taxa):
    index = {g:f for f,genes in families for g in genes}
    seen = set()
    items = []
    for i,m in enumerate(markers):
        source = {index[x] for x in m}
        if len(source)!=1 or seen&source or len(set(owners[x] for x in m))!=len(m) or len(m)<2:
            raise ValueError("Markers reuse a family, have missing coverage or duplicate taxa")
        seen |= source
        items.append((f"Strict{i:05d}",tuple(sorted(m))))
    if {owners[x] for m in markers for x in m}!=set(taxa):
        raise ValueError("Missing taxa")
    return items


def run(path,build,args):
    if any(Path(m.__file__).resolve().parent!=build.resolve() for m in (app,pp)):
        raise ValueError("Wrong application")
    markers = json.loads(path.read_text())
    def choose(records,owners,sequences,expected):
        return select(markers,records,owners,expected)
    pp.select_species_tree_families = choose
    sys.argv = ["orthohmm",*args]
    app.main(args)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
