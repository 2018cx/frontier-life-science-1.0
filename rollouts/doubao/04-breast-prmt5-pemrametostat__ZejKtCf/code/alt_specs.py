import pandas as pd, numpy as np, json, warnings
from scipy import stats
warnings.filterwarnings('ignore')
D='/app/data/depmap'
eff24=pd.read_csv(f'{D}/CRISPRGeneEffect_24q4.csv', index_col=0)
pcol=lambda d,g: d.columns[d.columns.str.startswith(g+' ')][0]
pr=eff24[pcol(eff24,'PRMT5')]

def lin_adj(d, flag, score):
    d=d.dropna(subset=[score]).copy()
    L=pd.get_dummies(d['LINEAGE'].fillna('NA'),drop_first=True).astype(float)
    X=np.column_stack([np.ones(len(d)),d[flag].astype(float),L.values]); y=d[score].values
    B=np.linalg.pinv(X.T@X)@X.T@y; r=y-X@B
    se=np.sqrt((r**2).sum()/(len(y)-X.shape[1])*np.linalg.pinv(X.T@X)[1,1])
    t=B[1]/se; p=2*stats.t.sf(abs(t),len(y)-X.shape[1])
    a=d.loc[d[flag]==1,score]; b=d.loc[d[flag]==0,score]
    return B[1],t,p,a.mean(),b.mean(),len(a),len(b)

# ---- MTAP control ----
cna=pd.DataFrame(json.load(open('inputs/mtap_cna.json')))
mut=pd.DataFrame(json.load(open('inputs/mtap_mut.json')))
trunc={'Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins','Splice_Site','Translation_Start_Site','Nonstop_Mutation'}
mtap_del=set(cna.loc[cna.alteration==-2,'sampleId'])
mtap_tr=set(mut.loc[mut.mutationType.isin(trunc),'sampleId']) if len(mut) else set()
pan=pd.read_csv('inputs/pan2019_master.csv').dropna(subset=['prmt5_chronos'])
pan['mtap_null']=pan.sampleId.isin(mtap_del|mtap_tr)
print('MTAP-null among screened:', pan.mtap_null.sum())
print('MTAP control: beta=%+.4f t=%+.2f p=%.2e means %.3f vs %.3f n=%d/%d'%lin_adj(pan,'mtap_null','prmt5_chronos'))
# breast only
br=pan[pan.LINEAGE=='breast']
a=br.loc[br.mtap_null,'prmt5_chronos']; b=br.loc[~br.mtap_null,'prmt5_chronos']
print('breast MTAP-null n=%d mean %.3f vs WT n=%d %.3f MW p=%.3f'%(len(a),a.mean(),len(b),b.mean(),stats.mannwhitneyu(a,b).pvalue))

# ---- RB1 mRNA-low (2025 TPM, pan-cancer) ----
pc=pd.read_csv('inputs/pancancer_master.csv').dropna(subset=['prmt5_chronos','RB1_TPM']).rename(columns={'ONCOTREE_LINEAGE':'LINEAGE'})
pc['rb1_low']=pc.RB1_TPM < pc.RB1_TPM.quantile(0.10)
print('\nRB1 mRNA lowest-decile: beta=%+.4f t=%+.2f p=%.2e means %.3f vs %.3f n=%d/%d'%lin_adj(pc,'rb1_low','prmt5_chronos'))
# breast-only RB1 TPM correlation
brc=pc[pc.LINEAGE=='Breast'].dropna(subset=['RB1_TPM'])
rho=stats.spearmanr(brc.RB1_TPM, brc.prmt5_chronos)
print('breast Spearman RB1_TPM vs PRMT5 effect: rho=%+.3f p=%.3f n=%d'%(rho.statistic,rho.pvalue,len(brc)))

# ---- ER+ test on 2025 expression (53 screened breast) ----
brc['ER_pos']=brc.ESR1>=3.2
print('\n2025 panel breast: n=%d ER+=%d'%(len(brc),brc.ER_pos.sum()))
a=brc.loc[brc.ER_pos,'prmt5_chronos']; b=brc.loc[~brc.ER_pos,'prmt5_chronos']
print('PRMT5 effect ER+ mean %.3f vs ER- %.3f MW p=%.3f Cohen d=%+.2f'%(a.mean(),b.mean(),stats.mannwhitneyu(a,b).pvalue,(a.mean()-b.mean())/np.sqrt((a.var()+b.var())/2)))
# ESR1 continuous
rho2=stats.spearmanr(brc.ESR1, brc.prmt5_chronos)
print('breast Spearman ESR1 vs PRMT5 effect: rho=%+.3f p=%.3f'%(rho2.statistic,rho2.pvalue))

# ---- 2019 subtype-label ER sensitivity ----
br19=pd.read_csv('inputs/breast_screened.csv').dropna(subset=['prmt5_chronos'])
br19['ER_label']=br19.subtype.isin(['luminal','luminal_HER2_amp'])
for flag in ['ER_pos','ER_label']:
    a=br19.loc[br19[flag]==True,'prmt5_chronos']; b=br19.loc[br19[flag]==False,'prmt5_chronos']
    print(f'2019 {flag}: n={len(a)}/{len(b)} means {a.mean():.3f}/{b.mean():.3f} MW p={stats.mannwhitneyu(a,b).pvalue:.3f}')
