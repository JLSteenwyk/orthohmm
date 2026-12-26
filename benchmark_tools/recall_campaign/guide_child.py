"""R360 research process: replay an HMM-estimated guide and mark its origin explicitly."""
import json
from pathlib import Path
import sys

import orthohmm.orthohmm as app
from orthohmm import phylogeny_pipeline as pp

SOURCE = "research_replay_R359_HMM_query_normalized_NJ_min_variance"


def run(build,guide,sha,args):
    if (any(Path(m.__file__).resolve().parent!=build.resolve() for m in (app,pp))
            or pp._sha256_file(guide)!=sha or guide.stem not in ("observed","sparse")):
        raise ValueError("Wrong app or guide")

    def estimate(records,sequences,owners,files,config,folder,cpu,markers_done=None):
        if (config.species_tree_mode!="infer" or config.species_tree_rooting!="min_variance"
               or config.species_tree or int(cpu)!=4):
            raise ValueError("Unexpected configuration")
        path = folder/"species_tree.rooted.nwk"
        pp._atomic_write(path,guide.read_text())
        if pp._sha256_file(path)!=sha:
            raise ValueError("Unexpected species tree")
        info = dict(families=0,checkpoint_hit=False,research_replay=True,source=SOURCE,
                    method=guide.stem,tree_sha256=sha,proteins=len(sequences))
        pp._atomic_write(folder/"research_guide.json",json.dumps(info,sort_keys=True))
        return pp.parse_species_tree(path,files),info

    original = pp._write_stage_outputs
    def tagged(outcomes,cluster,directory,owners,manifest,**kwargs):
        if manifest["species_tree_inference"]["source"]!=SOURCE or manifest["species_tree_sha256"]!=sha:
            raise ValueError("Not an HMM guide")
        return original(outcomes,cluster,directory,owners,dict(manifest,species_tree_source=SOURCE),**kwargs)

    pp._infer_species_tree = estimate
    pp._write_stage_outputs = tagged
    sys.argv = ["orthohmm",*args]
    app.main(args)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],sys.argv[4:])
