"""Rebuild main Figures 2 and 3 and Table S4 from the complete matched panel."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.stats import rankdata
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201'))
from figure_style import SOFTWARE_NAMES, SOFTWARE_COLORS, INK, GRID, NEUTRAL, configure

SOURCE = HERE.parents[1]/'benchmark_tools/results/matched_comparator_panel_final_20261219/benchmark_precision_recall_f1.tsv'
NAMES = ['OrthoBench','QfO VGNC','QfO SwissTrees','QfO TreeFam-A (supporting)','Three Kingdoms (supplementary)']
LABELS = ['OrthoBench','VGNC','SwissTrees','TreeFam-A','Three Kingdoms']
COLORS = {v: SOFTWARE_COLORS[k] for k,v in SOFTWARE_NAMES.items()}


def frontier(xy):
    return np.array([not np.any(np.all(xy >= point, axis=1) & np.any(xy > point, axis=1))
                     for point in xy])


def calculate():
    with SOURCE.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    data = {(r['Configuration'],r['Benchmark']): [float(r[k]) for k in ('F1','Recall','Precision')]
            for r in rows}
    if len(data) != len(rows) or len(rows) != 50:
        raise ValueError('Require 50 unique scores')
    names = np.array(list(COLORS))
    values = np.array([[data[m,b] for b in NAMES] for m in names])
    if not np.all((values>=0)&(values<=1)):
        raise ValueError('Invalid scores')
    f = values[:,:,0]
    order = np.argsort(-f.mean(axis=1),kind='stable')
    names,values,f = names[order],values[order],f[order]
    ranks = rankdata(-f,method='average',axis=0)
    balanced = (f[:,0]+f[:,1:4].mean(axis=1)+f[:,4])/3
    primary = f[:,:3].mean(axis=1)
    means = np.column_stack([f.mean(axis=1),balanced,primary])
    fronts = np.array([frontier(values[:,i,1:]) for i in range(5)]).T
    return names,values,ranks,means,fronts


def save(fig, folder, name):
    for ext in ['pdf','svg','png']:
        fig.savefig(folder/(name+'.'+ext),dpi=450)
    plt.close(fig)


def draw(out):
    configure()
    out.mkdir(exist_ok=True,parents=True)
    names,v,ranks,means,fronts = calculate()
    colors = [COLORS[m] for m in names]
    with (out/'Table_S4.tsv').open('w') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['configuration','mean_F1','mean_rank','dataset_balanced_F1','primary_mean_F1',
                    'primary_joint_frontier']+[b+'_'+s for b in LABELS for s in ['F1','rank','PR_frontier']])
        for i,m in enumerate(names):
            w.writerow([m,means[i,0],ranks[i].mean(),*means[i,1:],frontier(v[:,:3,0])[i]]+
                       [x for j in range(5) for x in (v[i,j,0],ranks[i,j],fronts[i,j])])
    fig = plt.figure(figsize=(500/72,308/72))
    def label(x,y,s,**kw):
        fig.text(x,y,s,va='center',**kw)
    for j,(title,metric) in enumerate([('A   Mean F1 (%)',means[:,0]*100),
                                        ('B   Mean rank',ranks.mean(axis=1))]):
        left = .204+.405*j
        ax = fig.add_axes([left,.39,.321,.49])
        label(left,.949,title,fontsize=12,weight='bold')
        label(left+.326,.949,'Higher is better' if not j else 'Lower is better',ha='right',fontsize=8,color=NEUTRAL)
        ax.set_ylim(9.6,-.6)
        ax.set_yticks([])
        ax.set_axisbelow(True)
        ax.grid(axis='x',color=GRID,lw=.7)
        ax.tick_params(labelsize=9)
        ax.spines['left'].set_visible(False)
        ax.set_xlim((0,100) if not j else (.7,10.3))
        ax.set_xticks([0,25,50,75,100] if not j else [1,3,5,7,10])
        for i,m in enumerate(names):
            y=.39+.49*(9.6-i)/10.2
            if not j:
                label(.184,y,m,ha='right',fontsize=9.4)
                ax.barh(i,metric[i],height=.56,color=colors[i])
            else:
                for rank,count in zip(*np.unique(ranks[i],return_counts=True)):
                    offsets=(np.arange(count)-(count-1)/2)*.255
                    ax.scatter(np.repeat(rank,count),i+offsets,color=colors[i],s=10,
                               edgecolors=INK,lw=.35,zorder=3)
                ax.plot([metric[i]]*2,[i-.39,i+.39],color=INK,lw=1.4,zorder=2)
            label(left+.369,y,f'{metric[i]:.2f}' if not j else f'{metric[i]:.1f}',fontsize=9.5,ha='right',weight='bold')
    label(.016,.257,'C   Sensitivity to benchmark weighting',weight='bold',fontsize=12)
    for j,title in enumerate(['Five benchmarks','Three datasets','Primary benchmarks']):
        label(.019,.192-.068*j,title,fontsize=9.4)
        for i,idx in enumerate(np.argsort(-means[:,j])[:3]):
            x=.246+.254*i
            y=.192-.068*j
            label(x,y,str(i+1),weight='bold',fontsize=9)
            label(x+.024,y,names[idx],fontsize=9)
            label(x+.225,y,f'{100*means[idx,j]:.2f}',ha='right',fontsize=9,weight='bold')
    save(fig,out,'Figure_2')
    fig=plt.figure(figsize=(500/72,514/72))
    label(.012,.978,'A   F1 by benchmark (%)',weight='bold',fontsize=12)
    label(.98,.978,'Bold values mark the precision-recall frontier',fontsize=9,ha='right',color=NEUTRAL)
    for j,b in enumerate(LABELS):
        label(.29+.149*j,.933,b,ha='center',fontsize=9.2,weight='bold')
    for i,m in enumerate(names):
        y=.899-i*.0285
        fig.add_artist(Line2D([.023],[y],transform=fig.transFigure,marker='o',ms=6,
                              color=colors[i],mec=INK,mew=.4))
        label(.041,y,m,fontsize=9.4)
        for j in range(5):
            label(.29+.149*j,y,f'{100*v[i,j,0]:.2f}',ha='center',fontsize=9.5,
                  weight='bold' if fronts[i,j] else 'normal',color=INK if fronts[i,j] else NEUTRAL)
    for k,j in enumerate([0,1,1,2,3,4]):
        x=.085+.327*(k%3)
        y=.379-.312*(k//3)
        ax=fig.add_axes([x,y,.236,.208])
        xy=v[:,j,1:]*100
        line=np.unique(xy[fronts[:,j]],axis=0)
        ax.step(*line.T,where='pre',color=INK,lw=1.3,zorder=2)
        ax.scatter(*xy.T,c=colors,s=28,edgecolors=INK,linewidths=.4,zorder=3)
        ax.scatter(*line.T,s=63,facecolors='none',edgecolors=INK,linewidths=.75,zorder=4)
        limits=[(12,89,29,103),(79,101,0,105),(96.5,98.7,98.65,99.7),
                (54,91,51,99),(41,94,57,100),(67,101,98.9,100.08)][k]
        ax.axis(limits)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.tick_params(labelsize=8.2,pad=2)
        ax.set_xlabel('Recall (%)',fontsize=9,labelpad=1)
        ax.set_ylabel('Precision (%)',fontsize=9,labelpad=1)
        ax.set_title('BCDEFG'[k]+'   '+('VGNC detail' if k==2 else LABELS[j]),fontsize=10,pad=7)
    save(fig,out,'Figure_3')


if __name__=='__main__':
    draw(Path(sys.argv[1]))
