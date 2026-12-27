"""Before publication, require all newly derived contrasts to match the original matched-graph results."""
from common import HERE, REC, digest, read
from report import table
from validation_register import check
import path_balance as analysis
import search_paths as raw


def reconcile(rows,source):
    remaining = {(c,m) for c in (*analysis.CASES,"overall") for m in analysis.METRICS}
    for row in rows:
        c,m=row["condition"],row["metric"]
        if m=="homology_recall":
            continue
        remaining.remove((c,m))
        item=source[c][m]
        for a in analysis.ARMS:
            check(row[a],item[a+"_mean"],(c,m,a))
        check(row["delta"]*100,item["difference_percentage_points"],(c,m))
        for name,key in (("","marginal_95_percent_ci"),("adjusted_","bonferroni_8_ci")):
            if name and m!="f1":
                continue
            for col,value in zip(("low","high"),item[key],strict=True):
                check(row[name+col]*100,value,(c,m,col,key))
        for seed,value in zip(analysis.SEEDS,item["seed_differences_percentage_points"],strict=True):
            check(row["delta_"+seed]*100,value,(c,m,seed))
    if remaining:
        raise ValueError(remaining)


def run():
    dest=REC/"results"/"R904-history"
    proof=read(dest/"verified.json")
    if (proof["script"]!=digest(raw.__file__) or proof["sources"]!=raw.DATA
            or proof["reader"]!=digest(raw.search.__file__)
            or proof["converter"]!=digest(HERE.parent/"prepare_matched_graph_inputs.py")
            or proof["protocol"]!=digest(HERE/"SEARCH_PATHS.md")):
        raise ValueError("raw inputs")
    for name,signature in proof["files"].items():
        file=(dest/name).read_text().splitlines()
        other=(HERE/("R904_"+name)).read_text().splitlines()
        if digest(dest/name)!=signature or len(file)!=len(other) or any(
                ((("dataset" if i==0 else "history")+"\t"+a)!=b)
                for i,(a,b) in enumerate(zip(file,other))):
            raise ValueError(("collection",name))
    effects,contributions=analysis.report(*analysis.inputs())
    *_,old=raw.original()
    reconcile(effects,old["contrasts"])
    table(HERE/"R905_effects.tsv",effects)
    table(HERE/"R905_contributions.tsv",contributions)


if __name__=="__main__":
    run()
