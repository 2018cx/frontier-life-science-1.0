from pathlib import Path
import re,sys
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
r=Path('/app/data/raw');out=Path('/app/analysis/tables');
model=pd.read_csv(r/'Model.csv'); model=model[model.OncotreeCode.isin(['SKCM','MEL'])].copy(); mids=set(model.ModelID)
keep=['ModelID','HugoSymbol','ProteinChange','MolecularConsequence','VepImpact','AF','DP']; m=[];samples=set()
for x in pd.read_csv(r/'Mutations.csv',usecols=keep,chunksize=50000,low_memory=False):
 x=x[x.ModelID.isin(mids)];samples.update(x.ModelID);m.append(x[x.HugoSymbol.isin(['BRAF','NRAS','KRAS','HRAS','NF1'])]);
m=pd.concat(m,ignore_index=True);m['protein']=m.ProteinChange.fillna('').str.split(':').str[-1].str.replace(r'^p\.','',regex=True); print('models mutation file',len(samples),'BRAF sample HGVS',m[m.HugoSymbol.eq('BRAF')].protein.value_counts().head(22).to_dict());
b=m[m.HugoSymbol.eq('BRAF') & m.VepImpact.isin(['HIGH','MODERATE'])]; e=set(m[m.HugoSymbol.eq('BRAF') & m.protein.eq('V600E')].ModelID); other=set(b.ModelID)-e
print('V600E distinct standard mutation calls',m[m.ModelID.isin(e)&m.HugoSymbol.eq('BRAF')&m.protein.eq('V600E')][['ProteinChange','VepImpact']].value_counts().to_dict());print('statuses',len(e),len(other),len(samples-e-other));
ras=set(m[m.HugoSymbol.isin(['NRAS','KRAS','HRAS']) & m.protein.str.fullmatch(r'(Q61|G12|G13)[A-Z]')].ModelID);model['BRAF_group']=model.ModelID.map(lambda y:'V600E' if y in e else 'other_BRAF_altering' if y in other else 'no_BRAF_altering_call' if y in samples else 'mutation_data_unavailable');model['RAS_hotspot']=model.ModelID.isin(ras);model['BiologicalUnit']=model.PatientID.fillna(model.ModelID);
print('genotypes',model.groupby(['OncotreeCode','BRAF_group','RAS_hotspot']).size().to_dict());model.to_csv(out/'depmap_model_groups.csv',index=False);m.to_csv(out/'depmap_MAPK_mutations.csv',index=False)

def summarize(x,genes,tag):
 rng=np.random.default_rng(598);res=[]
 for g in genes:
  a=x[x.BRAF_group.eq('V600E')][g].dropna().to_numpy();b=x[x.BRAF_group.eq('no_BRAF_altering_call')][g].dropna().to_numpy();c=x[x.BRAF_group.eq('other_BRAF_altering')][g].dropna().to_numpy();
  if len(a)<2 or len(b)<2:continue
  comp=mannwhitneyu(a,b,alternative='two-sided'); dif=np.median(rng.choice(a,(8000,len(a))),axis=1)-np.median(rng.choice(b,(8000,len(b))),axis=1);lo,hi=np.quantile(dif,[.025,.975]);res.append([g,len(a),len(b),len(c),np.median(a),np.median(b),np.median(c) if len(c) else np.nan,np.median(a)-np.median(b),lo,hi,comp.pvalue,1-comp.statistic/len(a)/len(b)])
 df=pd.DataFrame(res,columns=['feature','n_V600E','n_no_altering','n_other','median_V600E','median_no_altering','median_other','delta_medians','boot_lo','boot_hi','MW_two_sided','P_V600E_lower_with_half_ties']);print(tag,df.round(4).to_string(index=False));df.to_csv(out/(tag+'.csv'),index=False);return df

def aggregate(df,genes):
 print('discordant group per patient',df.groupby('BiologicalUnit').BRAF_group.nunique().value_counts().to_dict()); conflicts=df.groupby('BiologicalUnit').BRAF_group.transform('nunique').gt(1);return df[~conflicts].groupby(['BiologicalUnit','BRAF_group'],as_index=False)[genes].median()
if (r/'Effect.csv').exists():
 genes=['BRAF','RAF1','ARAF','MAP2K1','MAP2K2','MAPK1','MAPK3','NRAS','KRAS','HRAS','RPA3','PSMB2','POLR2D','HPRT1','GAPDH','RPL7'];f=pd.read_csv(r/'Effect.csv',usecols=lambda h: not h or h == 'Unnamed: 0' or bool(re.match(r'^(?:'+'|'.join(genes)+r') \(',h)));f=f.rename(columns={i:i.split(' (')[0] if ' (' in i else 'ModelID' for i in f});print('all released effect obs',len(f));d=model.merge(f,on='ModelID',validate='1:1');d.to_csv(out/'depmap_gene_effect.csv',index=False);print('model overlap',len(d),d.groupby(['OncotreeCode','BRAF_group','RAS_hotspot']).size().to_dict());summarize(aggregate(d,genes),genes,'CRISPR_skin_melanoma');summarize(aggregate(d[d.OncotreeCode.eq('SKCM')],genes),['BRAF','RAF1','MAP2K1','MAPK1'],'CRISPR_explicit_SKCM');summarize(aggregate(d[~d.RAS_hotspot],genes),['BRAF','RAF1','MAP2K1','MAPK1'],'CRISPR_exclude_RAS_hotspot');
 for gen,sub in d.groupby('BRAF_group'):
  sub=sub[['BRAF','MAP2K1','MAPK1','RAF1']].dropna();print('within group BRAF with MEK ERK and RAF1',gen,len(sub),sub.corr(method='spearman').BRAF.round(3).to_dict())
if (r/'PRISM.csv').exists():
 # Select on compound name, dose and screen only. Do not consult target annotations.
 t=pd.read_csv(r/'prism_secondary_treatment.csv',usecols=['column_name','name','dose','screen_id']);t=t[t.name.eq('vemurafenib')];print('PRISM vemurafenib screen/dose',t.groupby('screen_id').dose.apply(lambda a:sorted(a.unique())).to_dict()); c=pd.read_csv(r/'prism_cell.csv');c=c[c.passed_str_profiling.eq(True) & c.depmap_id.notna()]; df=pd.read_csv(r/'PRISM.csv',usecols=['Unnamed: 0']+t.column_name.tolist()).rename(columns={'Unnamed: 0':'row_name'}); print('PRISM shape',df.shape);d=df.merge(c[['row_name','depmap_id']].drop_duplicates(),on='row_name',validate='1:1').merge(model,left_on='depmap_id',right_on='ModelID',validate='m:1');
 for screen,gg in t.groupby('screen_id'):
  # Median collapse multiple batches per concentration, then integrate LFC over common log-dose interval.
  v=d[['ModelID','BiologicalUnit','BRAF_group','OncotreeCode','RAS_hotspot']].copy(); dos=sorted(gg.dose.unique());scols=[]
  for dose in dos:
   name=str(dose);scols.append(name);v[name]=d[gg.loc[gg.dose.eq(dose),'column_name'].tolist()].median(axis=1);
  mask=v[scols].notna().all(axis=1);v=v[mask].copy();z=np.log10(dos);v['mean_logdose_LFC']=np.trapezoid(v[scols],x=z,axis=1)/(z[-1]-z[0]);v.to_csv(out/f'prism_vemurafenib_{screen}_full_curve.csv',index=False);print(screen,'complete model curves',v.groupby(['OncotreeCode','BRAF_group']).size().to_dict());summarize(aggregate(v,scols+['mean_logdose_LFC']),scols+['mean_logdose_LFC'],f'PRISM_{screen}');summarize(aggregate(v[~v.RAS_hotspot],['mean_logdose_LFC']),['mean_logdose_LFC'],f'PRISM_{screen}_exclude_RAS_hotspot');
  if (r/'Effect.csv').exists():
   w=v.merge(f[['ModelID','BRAF','RAF1','MAP2K1']],on='ModelID',how='inner');
   for nm,sub in [('pooled',w),*w.groupby('BRAF_group')]:
    print(screen,nm,'matched viability/gene effect n',len(sub),'rank rho',sub[['mean_logdose_LFC','BRAF','RAF1','MAP2K1']].corr(method='spearman').mean_logdose_LFC.round(3).to_dict())
