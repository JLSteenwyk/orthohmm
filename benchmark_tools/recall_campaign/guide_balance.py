"""R763. Reference pairs vs submitted pairs: these are distinct denominators."""
from endpoint_tables import keyed
from expansion_summary import A,B,C,D,SEQ,RS,RP,SITES,item
from common import HERE
from report import table
from validation_register import records


BINS = ("unmapped","one","two_three","four_plus")
TRANSITIONS = ((A,B),(C,D),(A,D),(D,RP),(SEQ,RS))
STATS = ("retained_tp","retained_fp","added_tp","added_fp","lost_tp","removed_fp")


def counts(data,start,end,names):
    rows = [data[start,end,k] for k in BINS]
    values = {k:[int(r[k]) for r in rows] for k in names}
    if any(min(v)<0 for v in values.values()):
        raise ValueError("Negative transition count")
    return values


def coverage(data,start,end,old,new):
    d = counts(data,start,end,("common","added","lost"))
    if (any(v[0] for v in d.values()) or sum(d["common"])+sum(d["lost"])!=old
            or sum(d["common"])+sum(d["added"])!=new):
        raise ValueError("Missing cross-species call")
    for i,k in enumerate(BINS):
        common,added,lost = [d[field][i] for field in ("common","added","lost")]
        yield dict(before=start,after=end,coverage=k,union=common+added+lost,
                   turnover=added+lost,gain=added-lost)


def changes(data,before,after,source,target,contrast):
    d = counts(data,before,after,(*STATS,"eligible","positives"))
    if (any(sum(d[k])!=int(contrast[k]) for k in STATS)
            or any(d[k][0] for k in (*STATS,"eligible"))
            or sum(d["positives"])!=int(source["tp"])+int(source["fn"])
            or sum(d["positives"])!=int(target["tp"])+int(target["fn"])):
        raise ValueError("Different reference transitions")
    for i in range(len(BINS)):
        t = d["retained_tp"][i]
        p = d["positives"][i]
        n = d["eligible"][i]
        added,lost = d["added_tp"][i],d["lost_tp"][i]
        if p<n or n<t+added+lost:
            raise ValueError("Not a partition of eligible pairs")
        yield dict(positives=p,eligible=n,changed_true=added+lost,delta_tp=added-lost,
                   changed_false=d["added_fp"][i]+d["removed_fp"][i],
                   delta_fp=d["added_fp"][i]-d["removed_fp"][i],
                   raw_d_recall=(added-lost)/p if p else None)


def study(ds):
    all_calls = keyed(records("R762_calls",dataset=ds),"before","after","coverage")
    results = []
    expected = {(a,b,level) for a,b in TRANSITIONS for level in BINS}
    if set(all_calls)!=expected:
        raise ValueError("Missing submission strata")
    for ep in SITES[ds]:
        panel = keyed(records("R762_counts",dataset=ds,endpoint=ep),"before","after","coverage")
        if set(panel)!=expected:
            raise ValueError("Missing reference strata")
        identities = set()
        for start,end in TRANSITIONS:
            label = "R665" if (start,end) in TRANSITIONS[:3] else "R662"
            a,b = [item(ds,label+"_cells",endpoint=ep,cell=k) for k in (start,end)]
            comparison = item(ds,label+"_differences",endpoint=ep,before=start,after=end)
            inputs = [int(r["predicted_cross_species_pairs"]) for r in (a,b)]
            output = coverage(all_calls,start,end,*inputs)
            score = list(changes(panel,start,end,a,b,comparison))
            identities.add(tuple((r["positives"],r["eligible"]) for r in score))
            for axis,ref in zip(output,score,strict=True):
                results.append(dict(dataset=ds,endpoint=ep,**axis,**ref))
        if len(identities)!=1:
            raise ValueError("Changing coverage")
    return results


def run():
    table(HERE/"R763_balance.tsv",[r for ds in ("qfo","three") for r in study(ds)])


if __name__=="__main__":
    run()
