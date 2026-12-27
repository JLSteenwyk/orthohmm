import pytest
from runtime_review import split,paired,archived


def test_excess_and_shorter_common_phases():
    def record(arm,i):
        return dict(block="C",size=8,mode="seq",genes=3,edges="e",search_data="s",
               alignments="NA",candidates="NA",gene_trees="NA",tree="NA",arm=arm,position=i,run=i,job=i,
               wall_s=20+i,cpu_s=20+i,other_busy_cores=4,added_stage_wall_s=2,added_stage_cpu_s=2)
    r = [record("control",0),record("candidate",1)]
    p = [dict(run=i,stage=k,seconds=t,cpu_s=t) for i,k,t in
         [(0,"search",19),(1,"search",18),(1,"missing_taxon_search",.5),(1,"family_recovery",1.5)]]
    for row in paired(r,p):
        assert row["delta_s"]==1 and row["delta_search_s"]==-1 and row["other_stage_delta_s"]==-1
    with pytest.raises(ValueError):
        list(paired(r,p[:-1]))
    r[1]["edges"]="different"
    with pytest.raises(ValueError):
        list(paired(r,p))


def test_missing_or_overlapping():
    with pytest.raises(ValueError):
        split(3,{"search":4})
    with pytest.raises(ValueError):
        list(archived([]))
