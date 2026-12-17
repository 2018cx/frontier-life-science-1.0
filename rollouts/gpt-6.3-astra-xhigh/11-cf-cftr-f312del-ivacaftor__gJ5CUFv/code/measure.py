"""Read only whitelisted observation cells. Never evaluate formulas or use cached results."""
from pathlib import Path
import itertools, math
import numpy as np
import pandas as pd
from scipy import stats
import openpyxl

base=Path(__file__).resolve().parent
out=base/'out'
out.mkdir(exist_ok=True)
w=openpyxl.load_workbook(base/'source/jci.insight.148841.sdd1.xlsx',data_only=False)
entries=[]
data={}
def take(fig,assay,group,region):
    s=w['Source Data for Figure '+fig]
    cells=[c for r in s[region] for c in r if c.value is not None]
    assert all(c.data_type=='n' and type(c.value) in (float,int) for c in cells)
    assert (assay,group) not in data
    x=np.array([c.value for c in cells],float)
    data[assay,group]=x
    entries.extend(dict(sheet=fig,endpoint=assay,group=group,cell=c.coordinate,observation=c.value) for c in cells)
    return x

def row(fig,assay,group,number,end='I'):
    return take(fig,assay,group,'B%d:%s%d'%(number,end,number))

for ref,col,end in [('F312del/F508del','B',9),('F508del/WT','D',9),('WT/WT','F',18)]:
    take('2','person_uA',ref,f'{col}7:{col}{end}')
for endpoint,r in [('i',6),('Po',15),('MBD',24),('IBI',33)]:
    row('4',endpoint,'WT',r)
    row('4',endpoint,'F312del',r+1)
doses=['Control','10 nM','100 nM','1 uM','10 uM']
for endpoint,r in [('VX_i',6),('VX_Po',18)]:
    for j,g in enumerate(doses):
        row('5',endpoint,g,r+j)
for r,g in enumerate(['F312del','F508del','WT'],6):row('6A','HEK',g,r,'D')
for r,g in enumerate(['WT','F312del_1','F312del_2'],21):row('6A','CFBE',g,r,'D')
for g,a,b in [('F312del_1',57,68),('F312del_2',70,73),('F508del_1',75,77),('F508del_2',79,82),('WT_1',84,87)]:
    take('6B','Isc_uA_cm2',g,f'C{a}:C{b}')
assert list(data['Isc_uA_cm2','F312del_2'])==[w.worksheets[4][f'B{i}'].value for i in range(20,24)]
pd.DataFrame(entries).to_csv(out/'observations.csv',index=False)

def write(name,rows):
    df=pd.DataFrame(rows)
    df.to_csv(out/(name+'.csv'),index=False)
    print(name,df.to_string(index=False,float_format=lambda n:f'{n:.6g}'),sep='\n')
    return df

def desc(a,g,x):
    n=len(x)
    ci=stats.t.ppf(.975,n-1)*stats.sem(x)
    return dict(endpoint=a,group=g,n=n,mean=np.mean(x),sd=x.std(ddof=1),lo=x.mean()-ci,hi=x.mean()+ci,median=np.median(x),minimum=x.min(),maximum=x.max())
write('summaries',[desc(a,g,x) for (a,g),x in data.items()])

def welch(y,x,conf=.95):
    test=stats.ttest_ind(y,x,equal_var=False)
    ci=test.confidence_interval(confidence_level=conf)
    return dict(diff=y.mean()-x.mean(),lo=ci.low,hi=ci.high,welch_p=test.pvalue,df=test.df)

def exact(y,x):
    # Randomization reference: all allocations to the smaller group, |difference| >= observed.
    a,b=sorted([y,x],key=len)
    z=np.r_[a,b]; n=len(a);m=len(b)
    idx=np.array(list(itertools.combinations(range(n+m),n)))
    sums=z[idx].sum(axis=1)
    d=np.abs(sums/n-(z.sum()-sums)/m)
    num=(d>=abs(a.mean()-b.mean())-1e-11).sum()
    return dict(extreme=num,allocations=len(idx),perm_p=num/len(idx))

def holm(p):
    ix=np.argsort(p);out=np.zeros(len(p))
    out[ix]=np.minimum(1,np.maximum.accumulate(np.asarray(p)[ix]*np.arange(len(p),0,-1)))
    return out

def contrast(a,g1,g0):
    y,x=data[a,g1],data[a,g0]
    return dict(endpoint=a,test=g1,ref=g0,ratio=y.mean()/x.mean() if x.mean() else np.nan,**welch(y,x),**exact(y,x))

def add_holm(rows):
    for k in ['welch_p','perm_p']:
        for row,adj in zip(rows,holm([r[k] for r in rows])):row[k+'_holm']=adj
    return rows

endpoints=['Po','i','IBI','MBD']
channel=[contrast(a,'F312del','WT') for a in endpoints]
for r in channel:
    a=r['endpoint'];y,x=data[a,'F312del'],data[a,'WT']
    r['ratio_pct_change']=100*(r['ratio']-1)
    r['rank_p']=stats.mannwhitneyu(y,x,method='exact').pvalue
    loo=np.r_[[np.delete(y,j).mean()-x.mean() for j in range(len(y))],[y.mean()-np.delete(x,j).mean() for j in range(len(x))]]
    r.update(loo_min=loo.min(),loo_max=loo.max())
write('channel',add_holm(channel))
write('individuals',[contrast('person_uA','F312del/F508del',ref) for ref in ['F508del/WT','WT/WT']])
write('maturation',[contrast(a,g,h) for a,g,h in [('HEK','F312del','WT'),('HEK','F312del','F508del'),('CFBE','F312del_1','WT'),('CFBE','F312del_2','WT')]])
write('clone_ratios',[dict(group=g,raw_ratio_to_one_WT_clone=x.mean()/data['Isc_uA_cm2','WT_1'].mean()) for (a,g),x in data.items() if a=='Isc_uA_cm2'])

# Compound metric and kinetic consistency check. Work with group means, no assumed record join across endpoints.
kin=[]
for g in ['WT','F312del']:
    po,i,ibi,mbd=[data[e,g].mean() for e in endpoints]
    kin.append(dict(group=g,Po=po,abs_i=abs(i),abs_i_x_Po=abs(i)*po,duty=mbd/(ibi+mbd),
                    duty_IBI_only=data['MBD','WT'].mean()/(ibi+data['MBD','WT'].mean()),
                    duty_MBD_only=mbd/(mbd+data['IBI','WT'].mean()),burst_entry_proxy=1/ibi))
kin.append({k:v/kin[0][k] if k!='group' else 'F312del/WT' for k,v in kin[1].items()})
write('kinetic_checks',kin)
# Sharp bracket over every assignment within each group for mean magnitude*Po if they were co-recorded.
prod={}
for g in ['WT','F312del']:
    aa=np.sort(abs(data['i',g])); pp=np.sort(data['Po',g]);prod[g]=np.mean(aa*pp[::-1]),np.mean(aa*pp)
write('pair_bounds',[dict(min_mutant_ratio=prod['F312del'][0]/prod['WT'][1],max_mutant_ratio=prod['F312del'][1]/prod['WT'][0])])

# Hypothetical within-column matching only. Signed differences are used for i.
sensitivity=[]
for a,g,h in [(e,'F312del','WT') for e in endpoints]+[(e,d,doses[0]) for e in ['VX_Po','VX_i'] for d in doses[1:]]:
    y,x=data[a,g],data[a,h];x=x[:len(y)];d=y-x
    ci=stats.ttest_rel(y,x).confidence_interval()
    signs=np.array(list(itertools.product([-1,1],repeat=len(d))))
    p=(abs(signs@d)>=abs(d.sum())-1e-11).mean()
    sensitivity.append(dict(endpoint=a,group=g,paired_n=len(d),paired_mean=d.mean(),paired_lo=ci.low,paired_hi=ci.high,sign_flip_p=p))
write('pairing_sensitivity',sensitivity)

# All exposed groups have one common comparator. Familywise intervals using Bonferroni over four concentrations per endpoint.
res=[];global_=[]
for a in ['VX_Po','VX_i']:
    groups=[data[a,d] for d in doses]
    omnibus=stats.f_oneway(*groups)
    kruskal=stats.kruskal(*groups)
    global_.append(dict(endpoint=a,F=omnibus.statistic,df1=len(groups)-1,df2=sum(map(len,groups))-len(groups),p=omnibus.pvalue,H=kruskal.statistic,kw_p=kruskal.pvalue))
    rr=[]
    for j,g in enumerate(doses[1:],1):
        result=contrast(a,g,doses[0]);sim=welch(groups[j],groups[0],1-.05/4)
        result.update(n=len(groups[j]),mean=groups[j].mean(),family_lo=sim['lo'],family_hi=sim['hi'])
        rr.append(result)
    res.extend(add_holm(rr))
write('drug',res)
write('omnibus',global_)

# Exploratory ordinal trends. Treat the control as the lowest rank, with no assigned molar log-dose.
trend=[]
for a in ['VX_Po','VX_i']:
    groups=[abs(data[a,g]) for g in doses]
    y=np.concatenate(groups)
    x=np.repeat(np.arange(len(groups)),[len(arr) for arr in groups])
    x=x-x.mean();y=y-y.mean()
    slope=x@y/(x@x)
    rank=stats.spearmanr(x,y)
    rng=np.random.default_rng(391826);total=200000
    yp=rng.permuted(np.broadcast_to(y,(total,len(y))),axis=1)
    perm_slope=(yp@x)/(x@x)
    trend.append(dict(endpoint=a,slope_per_step=slope,spearman=rank.statistic,spearman_p=rank.pvalue,
                 perm_draws=total,p_up=(1+(perm_slope>=slope-1e-12).sum())/(total+1),
                 p_two_sided=(1+(abs(perm_slope)>=abs(slope)-1e-12).sum())/(total+1)))
write('trend',trend)

# Percentile CIs for unpaired ratios. Resample available observations separately per endpoint.
rng=np.random.default_rng(391827)
ratios=[]
for a in endpoints:
    y,x=data[a,'F312del'],data[a,'WT']
    r=rng.choice(y,(100000,len(y))).mean(axis=1)/rng.choice(x,(100000,len(x))).mean(axis=1)
    lo,hi=np.quantile(r,[.025,.975]);ratios.append(dict(endpoint=a,ratio=y.mean()/x.mean(),lo=lo,hi=hi))
write('ratio_bootstrap',ratios)
