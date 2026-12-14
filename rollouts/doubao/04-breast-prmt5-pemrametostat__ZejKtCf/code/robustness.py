import pandas as pd, numpy as np, warnings
from scipy import stats
warnings.filterwarnings('ignore')
D='/app/data/depmap'
eff24=pd.read_csv(f'{D}/CRISPRGeneEffect_24q4.csv', index_col=0)
dep24=pd.read_csv(f'{D}/CRISPRGeneDependency_24q4.csv', index_col=0)
eff21=pd.read_csv(f'{D}/Achilles_gene_effect_21q4.csv', index_col=0)
df=pd.read_csv('inputs/pan2019_master.csv')
pcol=lambda d,g: d.columns[d.columns.str.startswith(g+' ')][0]

def lineage_adjusted(data, score_col, rb_col='rb1_loss_strict'):
    d=data.dropna(subset=[score_col]).copy()
    L=pd.get_dummies(d['LINEAGE'].fillna('NA'), drop_first=True).astype(float)
    X=np.column_stack([np.ones(len(d)), d[rb_col].astype(float).values, L.values])
    y=d[score_col].values
    B=np.linalg.pinv(X.T@X)@X.T@y
    resid=y-X@B
    s2=(resid**2).sum()/(len(y)-X.shape[1])
    se=np.sqrt(s2*np.linalg.pinv(X.T@X)[1,1])
    t=B[1]/se
    # group raw means
    g1=d.loc[d[rb_col]==1,score_col]; g0=d.loc[d[rb_col]==0,score_col]
    return B[1],t,2*stats.t.sf(abs(t),len(y)-X.shape[1]),g1.mean(),g0.mean(),len(g1),len(g0)

# build merged table for each endpoint/version
base=df.dropna(subset=['prmt5_chronos'])[['DepMapID','LINEAGE','rb1_loss_strict','rb1_loss_inclusive']].copy()
base['chronos']=eff24[pcol(eff24,'PRMT5')].reindex(base.DepMapID).values
base['depprob']=dep24[pcol(dep24,'PRMT5')].reindex(base.DepMapID).values
old=df.dropna(subset=['prmt5_ceres'])[['DepMapID','LINEAGE','rb1_loss_strict','rb1_loss_inclusive']].copy()
old['ceres']=eff21[pcol(eff21,'PRMT5')].reindex(old.DepMapID).values

print('=== PRMT5 RB1-loss vs WT, lineage-adjusted ===')
for data,col,lab in [(base,'chronos','Chronos 24Q4 effect'),(base,'depprob','24Q4 dependency probability'),(old,'ceres','CERES 21Q4 effect')]:
    b,t,p,m1,m0,n1,n0=lineage_adjusted(data,col)
    print(f'{lab:32s} beta={b:+.4f} t={t:+.2f} p={p:.2e} | raw means loss={m1:.3f} wt={m0:.3f} (n {n1}/{n0})')
b,t,p,m1,m0,_,_=lineage_adjusted(base,'chronos','rb1_loss_inclusive')
lab='Chronos inclusive RB1 def'; print(f'{lab:32s} beta={b:+.4f} t={t:+.2f} p={p:.2e} means {m1:.3f}/{m0:.3f}')

print('\n=== within-lineage raw contrasts (Chronos), lineages with >=5 RB1-loss ===')
rows=[]
for lin,sub in base.groupby('LINEAGE'):
    a=sub.loc[sub.rb1_loss_strict==1,'chronos']; c=sub.loc[sub.rb1_loss_strict==0,'chronos']
    if len(a)>=5:
        rows.append((lin,len(a),len(c),a.mean()-c.mean(), stats.mannwhitneyu(a,c).pvalue))
for r in sorted(rows,key=lambda x:x[3]): print('%-22s n=%2d/%2d diff=%+.3f MW p=%.3f'%r)

print('\n=== breast: ER+ vs ER- PRMT5 effect ===')
br=pd.read_csv('inputs/breast_screened.csv').dropna(subset=['prmt5_chronos'])
a=br.loc[br.ER_pos==True,'prmt5_chronos']; c=br.loc[br.ER_pos==False,'prmt5_chronos']
print('ER+ n=%d mean %.3f; ER- n=%d mean %.3f; MW p=%.3f'%(len(a),a.mean(),len(c),c.mean(),stats.mannwhitneyu(a,c).pvalue))
# continuous regression breast: chronos ~ ESR1 z + rb1
b2=br.dropna(subset=['ESR1']).copy()
X=np.column_stack([np.ones(len(b2)), (b2.ESR1-b2.ESR1.mean())/b2.ESR1.std(), b2.rb1_loss_strict.astype(float)])
y=b2.prmt5_chronos.values
B=np.linalg.lstsq(X,y,rcond=None)[0]
print('breast OLS betas: intercept %.3f ESR1(z) %+.4f RB1loss %+.4f'%tuple(B))

# genome-wide interaction: does any breast-specific ER x RB1 signal exist? check PRMT5 rank for ER+ contrast breast
Y=eff24.loc[br.DepMapID].dropna(axis=1,how='all'); Y=Y.apply(lambda c:c.fillna(c.mean()))
er=br.ER_pos.astype(int).values
md=Y.values[er==1].mean(0)-Y.values[er==0].mean(0)
r=pd.Series(md,index=Y.columns).sort_values()
g=r.index[r.index.str.startswith('PRMT5 ')][0]
print('\nPRMT5 ER+ vs ER- breast mean diff %+.3f, rank %d/%d (%.1f pctile)'%(r[g], list(r.index).index(g)+1, len(r), 100*(list(r.index).index(g)+1)/len(r)))
