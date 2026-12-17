"""Read observation cells only. All workbook addresses are one-based; no formulas or fill-forward across panels."""
from pathlib import Path
import itertools as it
import openpyxl as xl
import numpy as np
import pandas as pd
from scipy import stats
base=Path(__file__).resolve().parent
out=base/'out'
books={k:xl.load_workbook(base/f'raw/{k}.xlsx',data_only=False) for k in 'AB'}
A,B=books.values()
def clean(x):return ' '.join(x.split()) if isinstance(x,str) else x

def write(name,rows,show=True):
    df=pd.DataFrame(rows);df.to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.10g')
    if show:print(name+'\n'+df.round(5).to_string(index=False))

cells=[]
for src,book in books.items():
    for sheet in book:
        for row in sheet:
            for c in row:
                if c.value is not None:
                    assert c.data_type!='f'
                    cells.append(dict(source=src,sheet=sheet.title,cell=c.coordinate,type=c.data_type,value=clean(c.value)))
write('cells',cells,False)
write('labels',[r for r in cells if r['type']=='s'],False)
print('sheets', {k:len(b.sheetnames) for k,b in books.items()})

def block(w,r,c=2,n=3):
    x=np.array([w.cell(r,j).value for j in range(c,c+n)],dtype=float)
    assert np.isfinite(x).all()
    return x

def calc(x,y,x0,y0):
    # x=vector, y=WT, subscript 0=sgCtrl. Compute on the arithmetic means.
    a,b,u,v=np.asarray([np.mean(z) for z in [x,y,x0,y0]])
    return dict(EV=a,HIF=b,EV_SD=x.std(ddof=1),HIF_SD=y.std(ddof=1),gain=b-a,fold=b/a,
                gap=u-a,net=(b-a)-(v-u),rescued_raw=(b-a)/(u-a),rescued_net=1-(v-b)/(u-a),
                rescued_norm=1-(1-b/v)/(1-a/u),residual=v-b,
                min_HIF_minus_max_EV=min(y)-max(x))

def controls(w,rows,x,y):
    rows=list(rows);x0,y0=x(rows[0]),y(rows[0]); records=[]
    print(w.title, 'reference means SDs',x0.mean(),x0.std(ddof=1),y0.mean(),y0.std(ddof=1),'diff',y0.mean()-x0.mean())
    for r in rows[1:]:
        a,b=x(r),y(r);rec=calc(a,b,x0,y0)
        # Delete exactly one entry independently in each of four arms: all combinations.
        loo=[calc(*z)['net'] for z in it.product(*[[np.delete(k,i) for i in range(len(k))] for k in (a,b,x0,y0)])]
        records.append(dict(row=r,**rec,loo_min=min(loo),loo_max=max(loo)))
    return records

w=A['Figure 1']; t=[]
for r in [3,4,5]:
    ref=block(w,r)
    for c in [2,5,8,11,14]:
        x=block(w,r,c); t.append(dict(model=clean(w.cell(r,1).value),condition=clean(w.cell(2,c).value),mean=x.mean(),SD=x.std(ddof=1),ratio=x.mean()/ref.mean(),suppression=1-x.mean()/ref.mean()))
write('A1J',t)
L=controls(w,range(8,13),lambda r:block(w,r),lambda r:block(w,r,5))
for rec in L:rec['guide']=clean(w.cell(rec['row'],1).value)
write('A1L',L)
df=pd.DataFrame(L); print('equal-guide means',df.mean(numeric_only=True).round(6).to_dict());print('pooled net/gap',df.net.mean()/df.gap.mean())
print('mean net by gene',df.groupby(df.guide.str.split().str[0]).net.mean())
print('leave one guide out NET',[(sum(df.net)-n)/3 for n in df.net])
# Conditional sampling sensitivity, hold guides fixed, shared control triplets sampled once per draw.
rng=np.random.default_rng(20261217)
obs=np.array([[block(w,r,c) for c in [2,5]] for r in range(8,13)])
idx=rng.integers(0,3,size=(50000,5,2,3)); mu=np.take_along_axis(obs[None],idx,axis=-1).mean(axis=-1)
delta=mu[:,:,1]-mu[:,:,0]; net=delta[:,1:].mean(axis=1)-delta[:,0];gap=mu[:,0,0]-mu[:,1:,0].mean(axis=1)
print('resample triplets, conditional percentiles net; net/gap',np.quantile(net,[.025,.975]),np.quantile(net/gap,[.025,.975]))
# Additional conditions; do not infer missing cell lines, endpoints, or identities of guides.
w=A['Figure 3'];t=[]
for r in (3,7):
    v,o=[block(w,r,c,6) for c in [2,8]]
    print('3C/D HIF2a row',r,'EV',v.mean(),'SOCS3 OE',o.mean(),'ratio',o.mean()/v.mean())
for r,p in zip([11,15,19],'HIJ'):
    x=np.array([block(w,r,c) for c in [2,5,8,11]])
    e,s,g,h=x.mean(axis=1)
    t.append(dict(panel='3'+p,EV=e,SOCS3=s,GFP=g,HIF=h,GFP_minus_SOCS3=g-s,HIF_minus_GFP=h-g,HIF_minus_SOCS3=h-s,
        unadjusted_gap_closed=(h-g)/(e-g) if abs(e-g)>.1 else np.nan,min_HIF_minus_max_GFP=min(x[3])-max(x[2])))
write('A3',t)
w=A['FIgure 6'];t=controls(w,[2,5,8,11,14],lambda c:block(w,11,c),lambda c:block(w,12,c))
for rec in t:rec['guide']=clean(w.cell(10,rec.pop('row')).value)
write('A6I',pd.DataFrame(t).rename(columns={'EV':'GFP','EV_SD':'GFP_SD'}))
w=A['Supplement Figure 4']
for r in [9,10,11,20]:
    means=np.array([block(w,r,c).mean() for c in ([2,5,8,11] if r==20 else [2,5,8])]);print('S4J/N',r,w.cell(r,1).value,'means',means,'ratios',means/means[0])
write('AS4L',controls(w,[15,16],lambda r:block(w,r),lambda r:block(w,r,5)))
# repeated values across panels: preserve only as within-panel measurements
for (s,r,c),(u,i,j) in [(('Figure 1',4,2),('Supplement Figure 4',10,2)),(('Figure 1',3,2),('FIgure 6',7,2)),(('Figure 1',3,2),('Supplement Figure 4',11,2))]:
    a,b=block(A[s],r,c),block(A[u],i,j);print('control reuse?',s,r,u,i,a,b,'identical:',np.array_equal(a,b))
w=A['Supplement Figure 2'];t=[]
for i in range(45,81,5):
    for r in range(i,i+3):
        x,v,z=[block(w,r,c).mean() for c in [3,6,9]]
        t.append(dict(model=clean(w.cell(45 if i==45 else i-1,1).value),marker=w.cell(r,2).value,sg1_ratio=v/x,sg2_ratio=z/x))
write('AS2L',t)
# Preserve ordering, including repeated guide labels.
t=[]
for sheet,rows in [('Figure 2',range(3,28,4)),('Supplement Figure 2',[17,21,25,29,33,37,41,86,97])]:
    w=A[sheet]
    for r in rows:
        starts=[c.column for c in w[r-1] if c.value];width=starts[1]-starts[0]
        v=[block(w,r,c,width).mean() for c in starts];t.append(dict(panel=w.cell(r-2,1).value,marker=w.cell(r,1).value,labels='|'.join(clean(w.cell(r-1,c).value) for c in starts),second_over_first=v[1]/v[0],third_over_first=v[2]/v[0]))
write('A2markers',t)
# Donors and repeated values in B
w=B['Fig S7B']; X=np.array([block(w,r,2,2).tolist()+block(w,r,5,2).tolist() for r in range(3,6)])
gc,gb,wc,wb=X.T; g=gb-gc; wtd=wb-wc; interaction=g-wtd
write('BS7B',dict(donor=[1,2,3],G_control=gc,G_drug=gb,WT_control=wc,WT_drug=wb,G_delta=g,WT_delta=wtd,GminusWT=interaction,
                   G_relative=gb/gc-1,WT_relative=wb/wc-1,relative_diff=gb/gc-wb/wc))
for label,v in [('G323E',g),('WT',wtd),('interaction',interaction),('relative_interaction',gb/gc-wb/wc)]:
    p=np.mean([abs(np.mean(v*np.array(signs)))>=abs(v.mean())-1e-10 for signs in it.product([-1,1],repeat=3)])
    print('S7B',label,'mean',v.mean(),'SD',v.std(ddof=1),'median',np.median(v),'paired t interval',stats.t.interval(.95,df=2,loc=v.mean(),scale=stats.sem(v)),'two-sided sign-flip p',p,'leave-one-out',[np.delete(v,i).mean() for i in range(3)])
for sheet in ['Fig 5B','Fig S7C']:
    x=np.array([block(B[sheet],r,2,2) for r in range(2,5)]);print(sheet,'paired drug-control',np.diff(x,axis=1).ravel(),'mean',np.diff(x,axis=1).mean())
w=B['Fig S1B']
for marker,rows in [('HIF1a',range(2,10)),('HIF2a',range(16,22))]:
    vals=[block(w,r,8).mean()/block(w,r,4).mean() for r in rows];print('S1B',marker,'KO/non-targeting by LRS sample',vals,'mean',np.mean(vals))
t=[]
for sheet in ['Fig S2B','Fig S2C']:
    w=B[sheet]
    for i in range(7):
        for h,oxygen in enumerate(['normoxia','hypoxia']):
            if sheet[-1]=='B':r,c,n=2+h*3,2+i*3,3;marker=clean(w.cell(1,c).value)
            else:r,c,n=2+i*4,3+h*4,4;marker=clean(w.cell(r,1).value)
            data=[]
            for k in range(3):
                values=[w.cell(r+k,j).value for j in range(c,c+n)]
                data.append(np.array([z for z in values if z is not None]))
            assert all(len(q)>0 for q in data)
            ref,bel,pt=data
            t.append(dict(panel=sheet,oxygen=oxygen,marker=marker,ns='/'.join(str(len(v)) for v in data),control=ref.mean(),bel=bel.mean(),pt=pt.mean(),bel_ratio=bel.mean()/ref.mean(),pt_ratio=pt.mean()/ref.mean(),bel_max_minus_ref_min=max(bel)-min(ref)))
write('BS2',t)
# Weekly series. Use one AUC per column, not one observation per week; verify columns for repeated trajectories.
t=[];series={}
for sheet,panel,start,stop,c0,c1,n in [('Figure 3','3N',27,33,2,10,8),('Figure 3','3Q',37,46,12,2,10),('Supplement Figure 3','S3E',7,15,2,9,7),('Figure 4','4X',41,47,2,9,7)]:
    w=A[sheet];rows=list(range(start,stop+1));week=np.array([int(w.cell(i,1).value[1:]) for i in rows]);
    groups=[np.array([block(w,r,c,n) for r in rows]) for c in [c0,c1]];series[panel]=groups
    ctrl,treat=groups
    auc=[np.trapezoid(x,x=week,axis=0) for x in groups]
    t.append(dict(panel=panel,control=clean(w.cell(start-1,c0).value),test=clean(w.cell(start-1,c1).value),n_per_group=n,first=week[0],last=week[-1],control_start_mean=ctrl[0].mean(),test_start_mean=treat[0].mean(),control_last_mean=ctrl[-1].mean(),test_last_mean=treat[-1].mean(),end_ratio=treat[-1].mean()/ctrl[-1].mean(),growth_difference=(treat[-1]-treat[0]).mean()-(ctrl[-1]-ctrl[0]).mean(),control_mean_AUC=auc[0].mean(),test_mean_AUC=auc[1].mean(),auc_ratio=auc[1].mean()/auc[0].mean(),median_auc_ratio=np.median(auc[1])/np.median(auc[0])))
write('Aweeks',t)
for i in [0,1]:
    print('3N W4:W10 vs S3E W3:W9 identical trajectories in group index',i,'(column indices zero-based inside group)',[(j,k) for j,x in enumerate(series['3N'][i].T) for k,y in enumerate(series['S3E'][i][:7].T) if np.array_equal(x,y)])
