"""R1015. Fixed yeast groups. Exclude pairs by sequence and allocate stratum errors by pillar."""
from collections import Counter,defaultdict
from itertools import combinations
from math import comb,isclose
import os
from pathlib import Path
import shutil
import sys

from benchmark_tools.assemble_ygob_validation import read_checkpoint,verify_file
from benchmark_tools.score_ygob_groups import read_predictions,membership,score_groups,statistics
from common import ARCHIVE,REC,digest,read,task_cpus,timed,write
import raw_rerun
import raw_score
from report import table
from validation_register import records
import yeast_verify as check


ARMS = ("control","recovery","orthofinder")
MODES = ("seq","phy")
SCOPES = ("full","drop_gene","drop_pillar")
SPLIT = ("screen_positive","screen_negative")
EXTERNAL = {"seq":"orthofinder_sequence_only","phy":"orthofinder_full"}
PEERS = ARCHIVE/"benchmark_tools/results/ygob_frozen_results_20260916.json"
FROZEN = "3927d81b1fd851eef3c8ce1343679558ef4f93bcfe2e643435e369587a44a4ef"


def verified(item):
    path = Path(item["path"])
    verify_file(path,item)
    return path


def predictions(genes,pillars):
    by = {}
    for name,arm,output in raw_rerun.tasks("ygob"):
        mode = raw_score.OURS[name]
        path,parser,h = raw_score.prediction("ygob",name,arm,Path(output))
        prior, = records("R827_scores",study="ygob",configuration=name,arm=arm)
        if parser!="named" or digest(path)!=h or h!=prior["prediction"]:
            raise ValueError("Not the archived prediction")
        data = read_predictions(path,"named_groups")
        summary = score_groups(data,pillars,genes)["records"]
        if raw_score.sufficient([(v["tp"],v["fp"],v["fn"],1.) for v in summary])!=prior["counts_sha"]:
            raise ValueError("Pillar accounting differs")
        by[mode,arm] = data
    if digest(PEERS)!=FROZEN:
        raise ValueError("Different OrthoFinder results")
    frozen = read(PEERS)
    admitted = read(verified(frozen["admission"]))["native"]
    prior = read(verified(frozen["full_results"]))["scores"]
    if dict(read(verified(admitted["orthofinder_environment"]))["packages"])["orthofinder"]!="3.1.5":
        raise ValueError("Wrong OrthoFinder installation")
    for mode,name in EXTERNAL.items():
        item = admitted["native_groups"][name]
        path = verified(item["native"])
        if mode=="seq" and item["format"]=="native_mcl_checkpoint":
            data = read_checkpoint(path,verified(item["sequence_ids"]),genes)
        elif mode=="phy" and item["format"]=="named_groups":
            data = read_predictions(path,item["format"])
        else:
            raise ValueError("Unmatched OrthoFinder output")
        if score_groups(data,pillars,genes)!=prior[name]:
            raise ValueError("Wrong OrthoFinder product")
        by[mode,"orthofinder"] = data
    if len(by)!=6 or any(membership(groups).keys()!=genes for groups in by.values()):
        raise ValueError("Missing or nonexhaustive prediction")
    return by


def labels(pillars,exact,scope):
    if scope not in SCOPES:
        raise ValueError("Unknown exclusion")
    for k,genes in pillars.items():
        overlap = not exact.isdisjoint(genes)
        if scope=="drop_pillar" and overlap:
            continue
        remaining = [g for g in genes if scope!="drop_gene" or g not in exact]
        if remaining:
            yield k,remaining


def common_groups(prior,new):
    # The common refinement retains exactly those co-memberships present in both partitions.
    x,y = map(membership,(prior,new))
    if x.keys()!=y.keys():
        raise ValueError("Different universes")
    groups = defaultdict(list)
    for g,u in x.items():
        groups[u,y[g]].append(g)
    return {str(i):part for i,part in enumerate(groups.values())}


def compare_rows(groups,keepers,expected):
    ref = membership(keepers)
    truth,errors = Counter(),Counter()
    for group in groups.values():
        for a,b in combinations([g for g in group if g in ref],2):
            x,y = ref[a],ref[b]
            if x==y:
                truth[x]+=1
            else:
                errors[x]+=1
                errors[y]+=1
    if len(expected)!=len(keepers):
        raise ValueError("Pillar count")
    for r in expected:
        key = r["pillar"]
        if (r["genes"]!=len(keepers[key]) or r["tp"]!=truth[key] or r["fp"]*2!=errors[key]
                or r["fn"]!=comb(len(keepers[key]),2)-truth[key]):
            raise ValueError("Original score and independent enumeration disagree")


def sufficient(raw,genes,pillars,exact,positive):
    if not positive<=pillars.keys() or not exact<=genes:
        raise ValueError("Unrecognized exposure")
    groups = dict(raw)
    for m in MODES:
        groups[m,"common"] = common_groups(groups[m,"control"],groups[m,"recovery"])
    indices = {k:dict(positive=int(k in positive)) for k in sorted(pillars)}
    signatures,patterns = {},[]
    for scope in SCOPES:
        refs = dict(labels(pillars,exact,scope))
        data = {k:dict(genes=len(part)) for k,part in refs.items()}
        for mode in MODES:
            for arm in (*ARMS,"common"):
                prefix = mode+"_"+arm
                study = groups[mode,arm]
                units = score_groups(study,refs,genes)["records"]
                compare_rows(study,refs,units)
                for u in units:
                    row = data[u["pillar"]]
                    row[prefix+"_tp"] = u["tp"]
                    row[prefix+"_fp2"] = int(2*u["fp"])
        for k,links in indices.items():
            if k not in data:
                links[scope] = 0
                continue
            row = data[k]
            key = tuple(row.items())
            if key not in signatures:
                number = len(signatures)+1
                signatures[key] = number
                patterns.append(dict(profile=number,**row))
            links[scope] = signatures[key]
    return patterns,list(indices.values())


def summarize(patterns,indices):
    scores,changes = [],[]
    for scope in (*SCOPES,*SPLIT):
        field = "full" if scope in SPLIT else scope
        keep = [patterns[r[field]-1] for r in indices if r[field] and
                (scope not in SPLIT or r["positive"]==int(scope=="screen_positive"))]
        n = sum(comb(r["genes"],2) for r in keep)
        if not n:
            raise ValueError("No scored positive pairs")
        base = dict(scope=scope,pillars=len(keep),singletons=sum(r["genes"]==1 for r in keep),
                    genes=sum(r["genes"] for r in keep),positive_pairs=n)
        for mode in MODES:
            counts = {}
            for arm in (*ARMS,"common"):
                prefix = mode+"_"+arm
                t = sum(r[prefix+"_tp"] for r in keep)
                f = sum(r[prefix+"_fp2"] for r in keep)/2
                counts[arm] = (t,f)
                if arm!="common":
                    if not t+f:
                        raise ValueError("No assessed predictions")
                    f1,p,recall = statistics([t,f,n-t])
                    scores.append(dict(**base,mode=mode,arm=arm,tp=t,fp=f,fn=n-t,
                                       precision=p,recall=recall,f1=f1))
            x,y = counts["common"]
            a,b = counts["recovery"]
            c,d = counts["control"]
            added = a-x+b-y
            changes.append(dict(scope=scope,mode=mode,retained_tp=x,retained_fp=y,added_tp=a-x,
                                added_fp=b-y,lost_tp=c-x,removed_fp=d-y,neither=n-c-a+x,
                                marginal_precision=(a-x)/added if added else None))
    return scores,changes


def original(scores,changes):
    for s in scores:
        if s["scope"]!="full":
            continue
        if s["arm"]=="orthofinder":
            old, = records("R158_context",arm=EXTERNAL[s["mode"]])
        else:
            old, = records("R158_scores",mode=s["mode"],arm=s["arm"])
        if any(not isclose(float(old[k]),s[k],abs_tol=1e-12,rel_tol=0) for k in
               ("tp","fp","fn","precision","recall","f1")):
            raise ValueError("Not full YGOB scores")
    for v in changes:
        if v["scope"]=="full":
            old, = records("R158_paired",mode=v["mode"])
            if any(not isclose(float(old[k]),v[k],abs_tol=1e-12,rel_tol=0) for k in
                   ("retained_tp","retained_fp","added_tp","added_fp","lost_tp","removed_fp","marginal_precision")):
                raise ValueError("Not original transitions")


def run(name):
    if task_cpus()!=1 or name!="R1015-ygob" or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Resources")
    dest = REC/"results"/name
    dest.mkdir()
    times = {}
    with timed(times,"bind"):
        root = check.checked("R1014-ygob",check.__file__)
        scopes = read(root/"sets.json")
        _,seqs,_,pillars,_ = check.load_yeast(read(check.src.OLD))
        genes = set(seqs)
        data = predictions(genes,pillars)
    with timed(times,"count"):
        patterns,indices = sufficient(data,genes,pillars,set(scopes["exact"]),set(scopes["positive"]))
        scores,changes = summarize(patterns,indices)
        original(scores,changes)
        for key,values in dict(profiles=patterns,units=indices,scores=scores,changes=changes).items():
            table(dest/(key+".tsv"),values)
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          prior=digest(root/"verified.json"),clock=times,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
