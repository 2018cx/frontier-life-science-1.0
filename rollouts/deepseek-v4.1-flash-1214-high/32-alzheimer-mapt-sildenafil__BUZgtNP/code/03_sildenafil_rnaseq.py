import pandas as pd, numpy as np, gzip
from pathlib import Path
from scipy.stats import pearsonr, spearmanr
from statsmodels.stats.multitest import multipletests
OUT=Path('/app/analysis/out')
raw=pd.read_excel('/app/analysis/data/GSE254742_raw_counts.xlsx')
samples=list(raw.columns[1:])
dose=np.array([0,10,25,50,75,100,0,10,25,50,75,100],float)
X=raw[samples].to_numpy(float); lib=X.sum(0)
cpm=X/lib*1e6; y=np.log2(cpm+1)
# NCBI gene annotation, primary symbols.
gi=pd.read_csv('/app/analysis/data/Homo_sapiens.gene_info.gz',sep='\t',compression='gzip',dtype=str,usecols=['GeneID','Symbol'])
mp=dict(zip(gi.GeneID.astype(str),gi.Symbol))
raw['symbol']=raw['Entrez Gene ID'].astype(str).map(mp)
# Unique symbols: retain rows with sufficient counts and unique symbol; report all MAPT-like rows separately.
mean_counts=X.mean(1)
mask=(mean_counts>=10)&raw.symbol.notna()&~raw.symbol.duplicated(keep=False)
X2=X[mask]; y2=y[mask]; syms=raw.loc[mask,'symbol'].values
# OLS slope for every gene on dose/10 (response in log2 CPM per +10 uM)
D=np.column_stack([np.ones(len(dose)),dose/10])
beta=np.linalg.lstsq(D,y2.T,rcond=None)[0]; resid=y2.T-D@beta
dfree=len(dose)-2; mse=(resid**2).sum(0)/dfree; xtx=np.linalg.inv(D.T@D)
se=np.sqrt(mse*xtx[1,1]); t=beta[1]/se
# normal approximation is adequate n=12 for screen; report FDR and exact small-data checks for MAPT.
from scipy.stats import t as tdist
p=2*tdist.sf(np.abs(t),dfree)
fdr=multipletests(p,method='fdr_bh')[1]
res=pd.DataFrame({'symbol':syms,'slope_log2CPM_per10uM':beta[1],'se':se,'t':t,'p':p,'fdr':fdr})
res.to_csv(OUT/'sildenafil_dose_genes.csv',index=False)
# Concentration summaries and exact six-dose rank association for selected genes.
sel=['MAPT','PDE5A','GUCY1A1','GUCY1B1','PRKG1','PRKG2','GSK3B','CDK5','CDK5R1','PPP2CA','PPP2R1A','PIN1','DYRK1A','BACE1','APP','NEFL','NEFM','STMN2','SYN1','SNAP25','MAP2','MAP1B','TUBB3','PDE1A','PDE1B','PDE1C']
rows=[]; summaries=[]
for s in sel:
 ix=np.where(raw.symbol.values==s)[0]
 if not len(ix): continue
 i=ix[0]; vals=y[i]; means=[vals[dose==d].mean() for d in sorted(set(dose))]
 rho,ps=spearmanr(sorted(set(dose)),means)
 rows.append({'symbol':s,'mean_log2CPM_by_dose':';'.join(f'{d:g}:{m:.3f}' for d,m in zip(sorted(set(dose)),means)),'dose_rho':rho,'six_level_p':ps})
 # print raw CPM averages by dose for MAPT/PDE5A
 summaries.append({'symbol':s,'mean_CPM_by_dose':';'.join(f'{d:g}:{cpm[i,dose==d].mean():.2f}' for d in sorted(set(dose)))})
pd.DataFrame(rows).to_csv(OUT/'sildenafil_selected_dose_response.csv',index=False)
pd.DataFrame(summaries).to_csv(OUT/'sildenafil_selected_cpm.csv',index=False)
print('library sizes',dict(zip(samples,lib.astype(int))))
print('expressed unique genes tested',len(res))
print('\nSelected linear dose effects (log2 CPM per +10 uM)')
print(res.set_index('symbol').reindex(sel).dropna().round(5).to_string())
print('\nMAPT exact replicate observations')
i=np.where(raw.symbol.values=='MAPT')[0][0]
print(pd.DataFrame({'sample':samples,'dose':dose,'raw_count':X[i].astype(int),'cpm':cpm[i].round(2),'log2cpm1':y[i].round(3)}).to_string(index=False))
print('\nTop 15 dose-associated genes')
print(res.sort_values('p').head(15).round(5).to_string(index=False))
