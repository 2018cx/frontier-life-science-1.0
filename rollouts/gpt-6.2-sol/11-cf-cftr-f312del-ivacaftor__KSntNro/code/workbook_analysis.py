from pathlib import Path
import itertools
import numpy as np
from openpyxl import load_workbook
from scipy import stats

P=Path(__file__).resolve().parent
W=load_workbook(P/'measurements.xlsx', data_only=False)

def raw(fig,ref):
    cells=W['Source Data for Figure '+str(fig)][ref]
    numbers=[]
    for row in cells:
        for x in row:
            assert x.data_type!='f', (fig,x.coordinate)
            if x.value is not None:
                assert isinstance(x.value,(float,int)),(fig,x.coordinate)
                numbers.append(x.value)
    return np.array(numbers)

def mean_desc(x):
    return f'{np.mean(x):.6f} (SD {np.std(x,ddof=1):.6f}; n={len(x)})'

def test(a,b):
    # a minus b, assuming independent sampled recordings/replicates within endpoint.
    d=np.mean(a)-np.mean(b)
    va=np.var(a,ddof=1)/len(a); vb=np.var(b,ddof=1)/len(b)
    df=(va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1))
    lo,hi=d+np.sqrt(va+vb)*stats.t.ppf([.025,.975],df)
    return f'diff {d:.6f}, Welch CI [{lo:.6f}, {hi:.6f}], p={stats.ttest_ind(a,b,equal_var=False).pvalue:.6g}'

def perm(a,b):
    n=len(a); total=len(a)+len(b); u=np.r_[a,b]; x=u.mean()
    obs=abs(a.mean()-b.mean()); omin=obs-1e-12
    return np.mean([abs((u[list(ind)].mean()-x)*total/(total-n))>=omin for ind in itertools.combinations(range(total),n)])

def comparison(label,a,b,permute=False):
    print(f'{label}: A {mean_desc(a)}; B {mean_desc(b)}; A/B {a.mean()/b.mean():.6f}; {test(a,b)}',f'; exact label-permutation p={perm(a,b):.6g}' if permute else '')

print('Fig2 donors: averages of four technical replicates; no assumed cross-genotype pairing')
mut,het,wt=(raw(2,r) for r in ('B7:B9','D7:D9','F7:F18'))
comparison('F312del/F508del versus F508del/WT',mut,het,True)
comparison('F312del/F508del versus WT/WT',mut,wt,True)

print('\nFig4 channel observation magnitude |i|, open probability Po, mean burst duration MBD, interburst interval IBI')
base={}
for name,r in [('abs_i',6),('Po',15),('MBD',24),('IBI',33)]:
    a,b=[raw(4,f'B{k}:I{k}') for k in (r+1,r)]
    if name=='abs_i': a,b=abs(a),abs(b)
    base[name]=(a,b)
    comparison(name+' mutant vs WT',a,b,True)
print('Ratio of mean i times mean Po, F312del / WT:',np.prod([a.mean()/b.mean() for a,b in [base['abs_i'],base['Po']]]))
for name,a,b in [('Po',*base['Po']),('IBI',*base['IBI'])]:
    diffs=np.array([np.delete(a,i).mean()-np.delete(b,j).mean() for i in range(len(a)) for j in range(len(b))]); print('Leave one per group out',name,diffs.min(),diffs.max())
welch_ps=np.array([stats.ttest_ind(a,b,equal_var=False).pvalue for a,b in base.values()])
perm_ps=np.array([perm(a,b) for a,b in base.values()])
for label,ps in [('Welch',welch_ps),('exact permutation',perm_ps)]:
    ii=np.argsort(ps); holm=np.empty_like(ps); holm[ii]=np.minimum(1,np.maximum.accumulate(np.arange(len(ps),0,-1)*ps[ii])); print(label,'Holm adjusted across all 4 Fig4 endpoints',dict(zip(base,holm)))

print('\nFig5 drug series (independent group analysis, recording IDs and pairing unknown)')
for name,r in [('abs_i',6),('Po',18)]:
    groups=[raw(5,f'B{k}:I{k}') for k in range(r,r+5)]
    if name=='abs_i':groups=[abs(a) for a in groups]
    print(name,'control',mean_desc(groups[0]),'omnibus ordinary ANOVA',stats.f_oneway(*groups))
    for dose,a in zip(('10 nM','100 nM','1 uM','10 uM'),groups[1:]):
        comparison(name+' '+dose+' versus control',a,groups[0])
    if name=='Po':
        rng=np.random.default_rng(312)
        y=np.concatenate(groups); x=np.repeat([0,1,2,3,4],list(map(len,groups)))
        x=x-x.mean(); obs=x@y/(x@x)
        null=(rng.permuted(np.tile(y,(50000,1)),axis=1)@x)/(x@x)
        print('Positive ordered dose trend test, control assigned ordinal 0 (not log(0)):', obs,(np.sum(null>=obs)+1)/(len(null)+1))

print('\nFig6A maturity index; normalized quantity, not absolute channel numbers')
for a,b in [(6,8),(6,7),(22,21),(23,21)]:
    comparison(f'rows {a} vs {b}',raw('6A',f'B{a}:D{a}'),raw('6A',f'B{b}:D{b}')) if b!=7 else print('F508del:',mean_desc(raw('6A','B7:D7')))

print('\nFig6B raw epithelial ΔIsc (replicates within clone, no across-clone p inference)')
wt=raw('6B','C84:C87')
for label,r in [('F312del C1','C57:C68'),('F312del C2','C70:C73'),('F508del C1','C75:C77'),('F508del C2','C79:C82'),('WT','C84:C87')]:
    a=raw('6B',r); print(label,mean_desc(a),f'fraction of observed WT clone mean (uncorrected) {a.mean()/wt.mean():.6f}')
print('Four qPCR sample columns B–E: triplicate values averaged per assay and column')
cq=np.array([[raw('6B',f'{c}{r}:{c}{r+2}').mean() for c in 'BCDE'] for r in (4,7,10)])
delta=cq[:2]-cq[2]
for k,d in enumerate(delta): print(f'Primer assay {k}: ΔCq {d}; 2^-ΔCq {2**-d}; mean {np.mean(2**-d)}')
equalassay=2**(-delta.mean(axis=0)); print('Equal log-weight across primer assays: per sample',equalassay,'mean',equalassay.mean())
assert np.array_equal(raw('6B','B20:B23'),raw('6B','C70:C73'))

if __name__=='__main__':
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':10,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,3,figsize=(11,3.5),width_ratios=(1,1,2),layout='constrained')
    def draw(ax, groups, labels, colors, title, ylabel):
        ax.set_title(title,loc='left',fontweight='bold',pad=12)
        ax.set_ylabel(ylabel)
        for k,(x,c) in enumerate(zip(groups,colors)):
            ax.scatter(k+np.linspace(-.115,.115,len(x)),x,s=21,color=c,alpha=.7,edgecolors='none')
            ax.hlines(x.mean(),k-.23,k+.23,color=c,linewidth=2.5,zorder=4)
        ax.set_xticks(range(len(labels)),labels);ax.set_xlim(-.45,len(labels)-.55)
        ax.grid(axis='y',alpha=.25);ax.set_axisbelow(True)
    for ax,name,title,ylabel in zip(axes,['Po','IBI'],['A   Baseline opening','B   Time between bursts'],['Open probability','Interval (workbook units)']):
        draw(ax,base[name][::-1],['WT','F312del'],['#3072A4','#A34F32'],title,ylabel)
    draw(axes[2],[raw(5,f'B{k}:I{k}') for k in range(18,23)],['Control','10 nM','100 nM','1 μM','10 μM'],['#5F6168']+['#A34F32']*4,'C   F312del + ivacaftor','Open probability')
    axes[0].set_ylim(.12,.52);axes[2].set_ylim(.12,.52)
    fig.savefig(P/'figures'/'channel_observations.svg')
