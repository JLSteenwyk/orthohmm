"""R631. Independent proposal competition followed by HMM rival vetoes."""
import os
import sys
from time import process_time,monotonic

import tree_offers as t
from common import HERE,REC,digest,timed,write
from panel import rows
from report import table

p,f,ti = t.p,t.f,t.ti


def policies(z):
    same = z["u"]==z["v"]
    clean,weak,direct = z["rival"]==0,z["both"]==0,z["anchored"]>0
    for key,include in (("open",same|~same), ("intact",same|z["intact"]),
                        ("disjoint",z["intact"] & ~z["overlap"])):
        for rule,mask in (("none",same|~same), ("direct",direct),
                          ("clean",clean), ("weak",weak),
                          ("confirmed",direct&clean), ("weak_confirmed",direct&weak)):
            yield key+"."+rule,include&mask


def run(ds,dest):
    ti.validate()
    clock,scores = {},[]
    dest.mkdir()
    with timed(clock,"sources"):
        d = f.cl.Input(ds)
        m,old,g,receipt = t.checked(d)
        reach = HERE/"R630_capacity.tsv"
        if p.opportunity(rows(reach))<.002:
            raise ValueError("Insufficient capacity")
        basis = ti.cache(d,"R625","relation")["extra"]
        panel = p.controls(d,g,old)
    for layer in t.NAMES:
        with timed(clock,"mutual_"+layer):
            z = ti.cache(d,"R630",layer)
            best = p.mutual(z,int(g.max())+1)
            selected = {k:v[best] for k,v in z.items()}
            add,index = p.certify(m,old["keys"],basis,selected)
        with timed(clock,"projection_"+layer):
            for label,mask in policies(selected):
                start,cpu = monotonic(),process_time()
                new,extra,stats = p.projection(g,selected,add,index,mask)
                stats.update(project_s=monotonic()-start,project_cpu_s=process_time()-cpu)
                scores.extend(p.assess(layer+"."+label,new,extra,stats,d,panel,len(old["keys"])))
    if len(scores)!=72*len(panel):
        raise ValueError("Incomplete projection")
    table(dest/"scores.tsv",scores)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),source=receipt,reach=digest(reach),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
