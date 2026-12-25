from pathlib import Path
from collections import Counter
from itertools import combinations
import json,sys,csv
def audit(panel):
    for n in (4,8,12):
        runs=[panel/f'b{i}-{n:02d}-of-phy' for i in range(1,4)]
        v=[json.loads((d/'validation.json').read_text()) for d in runs]
        for key in ('partition','mcl','rooted_topology','pair_set','distinct_pairs'):
            if len({r[key] for r in v})!=1:
                raise ValueError((n,key))
        dirs=[next(d.glob('out/Results_*/Orthologues')) for d in runs]
        names=sorted(p.name for p in dirs[0].glob('*.tsv'))
        if len(names)!=n or any(sorted(p.name for p in d.glob('*.tsv'))!=names for d in dirs):
            raise ValueError('incomplete tables')
        changes=Counter()
        for name in names:
            rows=[(d/name).read_bytes().splitlines(keepends=True) for d in dirs]
            for a,b in combinations(range(3),2):
                if rows[a]==rows[b]: continue
                changes['changed']+=1
                if sorted(rows[a])==sorted(rows[b]):
                    changes['row order']+=1
                    continue
                def canonical(lines):
                    def normalize(line):
                        og,taxon,x,y=line.rstrip().split(b'\t')
                        return og,taxon,tuple(sorted(x.split(b', '))),tuple(sorted(y.split(b', ')))
                    return Counter(map(normalize,lines[1:]))
                if rows[a][0]!=rows[b][0] or canonical(rows[a])!=canonical(rows[b]):
                    raise ValueError((name,a,b,'content'))
                changes['within row']+=1
        yield [n,3*n,changes['changed'],changes['row order'],changes['within row'],v[0]['distinct_pairs'],v[0]['pair_set'],v[0]['rooted_topology']]
if __name__=='__main__':
    writer=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    writer.writerow(['proteomes','file_comparisons','changed','row_order_only','requires_gene_sort','distinct_pairs','pair_set_sha256','topology_sha256'])
    writer.writerows(audit(Path(sys.argv[1])))
