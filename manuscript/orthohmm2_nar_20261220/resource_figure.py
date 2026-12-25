"""Render S7 from audited 32-core measurements, not diagnostic stage times."""
import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201'))
from figure_style import configure, SOFTWARE_NAMES, SOFTWARE_COLORS, GRID, INK

METHODS = {'new-seq': 'OH-S', 'of-seq': 'OF-S', 'new-phy': 'OH-P', 'of-phy': 'OF-F'}
METRICS = [('wall_s', 60, 'Elapsed time (min)'), ('cpu_s', 3600, 'CPU time (h)'),
           ('peak_anon_bytes', 2**30, 'Peak memory (GiB)')]


def write_tsv(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def collect(panel, transfer, out):
    data = json.loads(panel.read_text())
    audit = json.loads(transfer.read_text())
    rows = []
    stability = []
    for n in ('4', '8', '12'):
        for method, code in METHODS.items():
            m = data[n]['methods'][method]
            if method.startswith('new-') and (not m['consistent_outputs'] or
                    m['baseline_differences'] != {'1': [], '2': [], '3': []}):
                raise ValueError('Inference differences')
            for i in range(3):
                row = dict(proteomes=n, method=SOFTWARE_NAMES[code], block=i+1,
                           search_s='', phylogeny_s='')
                if method.startswith('new-'):
                    for stage in ('search','phylogeny'):
                        if stage in m['stages_wall_s']:
                            row[stage+'_s'] = m['stages_wall_s'][stage]['observations'][i]
                for field in ('wall_s','cpu_s','peak_anon_bytes','other_busy_cores','busy_siblings'):
                    values = m[field]['observations']
                    if len(values) != 3:
                        raise ValueError('Unbalanced design')
                    row[field] = values[i]
                rows.append(row)
    if not audit['passed']:
        raise ValueError('Unverified comparisons')
    for dataset in ('ygob','three','qfo'):
        for mode in ('seq','phy'):
            r = audit['results'][dataset+'-'+mode]
            checks = r['checks']
            if r['differences'] or r['base'] != r['new'] or not (checks['raw_checked'] and checks['expansion_checked']):
                raise ValueError('Transfer mismatch')
            stability.append(dict(dataset=dataset,mode=mode,genes=r['base']['genes'],
                                  groups=r['base']['groups'],candidates=checks['candidates'],
                                  hits=checks['hits'],scientific_files=r['base']['file_count'],
                                  differences=0))
    write_tsv(out/'Table_S1.tsv', rows)
    write_tsv(out/'Table_S2.tsv', stability)


def plot(table, out):
    configure()
    with table.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    fig, axes = plt.subplots(1, 3, figsize=(500/72, 212.389/72))
    fig.subplots_adjust(left=.254, right=.983, top=.857, bottom=.109, wspace=.22)
    for j, (ax, (field, scale, title)) in enumerate(zip(axes, METRICS)):
        ax.set_title('ABC'[j]+'   '+title, fontsize=10, pad=8)
        ax.set_ylim(13.1, -.6)
        ax.set_xlim(0, [54, 21, 10.5][j])
        ax.xaxis.set_major_locator(MaxNLocator(4, steps=[1,2,2.5,5,10]))
        ax.tick_params(labelsize=9)
        ax.set_yticks([])
        ax.spines['left'].set_visible(False)
        ax.grid(axis='x', color=GRID, lw=.8)
        for g, n in enumerate(('4','8','12')):
            offset = g*4.8
            if g:
                ax.axhline(offset-.9, color=GRID, lw=.8, xmin=-1.14 if not j else 0, clip_on=False)
            if not j:
                ax.text(-1.08, offset+1.5, n, transform=ax.get_yaxis_transform(),
                        ha='center', va='center', fontsize=11, weight='bold')
                if not g:
                    ax.text(-1.13, 1.063, 'Proteomes', transform=ax.transAxes, fontsize=10, weight='bold')
            for i, code in enumerate(METHODS.values()):
                y = offset+i
                name = SOFTWARE_NAMES[code]
                if not j:
                    ax.text(-.055, y, name, transform=ax.get_yaxis_transform(),
                            ha='right', va='center', fontsize=9)
                values = [float(r[field])/scale for r in rows if r['proteomes']==n and r['method']==name]
                if len(values)!=3:
                    raise ValueError('Missing observations')
                ax.plot([min(values),max(values)],[y,y],color=SOFTWARE_COLORS[code],lw=1.1)
                ax.scatter(values,[y-.24,y,y+.24],s=11,c=SOFTWARE_COLORS[code],
                           linewidths=.35,edgecolors=INK,clip_on=False,zorder=3)
    for ext in ('pdf','png','svg'):
        fig.savefig(out/('Figure_S7.'+ext), dpi=450)
    plt.close(fig)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    p.add_argument('--reports',nargs=2,type=Path)
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    if a.reports:
        collect(*a.reports, a.out)
    plot(a.out/'Table_S1.tsv', a.out)
