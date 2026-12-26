"""Research ablation: change only the primary candidate scores, never downstream searches."""
import sys

from orthohmm import orthohmm
from orthohmm.search import engine

original=engine.search_species_pair_indexed


def trial(query,target,*args,**options):
    if options.get("band_width")!=64:
        raise ValueError("Unexpected primary band")
    options["band_width"]=192
    result=original(query,target,*args,**options)
    n=result.candidate_count
    print(f"PROBE_PAIR {query.species_file} {target.species_file} {n} {n}",flush=True)
    return result


if __name__=="__main__":
    engine.search_species_pair_indexed=trial
    orthohmm.main(sys.argv[1:])
