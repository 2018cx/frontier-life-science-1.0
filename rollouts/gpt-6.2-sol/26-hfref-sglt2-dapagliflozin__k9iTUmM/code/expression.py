from pathlib import Path
import gzip,zipfile,tarfile,json,csv,io
import pandas as pd,numpy as np
import statsmodels.formula.api as smf
p=Path('/app/data/raw'); out=Path('/app/analysis/tables')
def load(k):
 b=(p/k).read_bytes();return json.loads(gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b)
genes={'SLC5A2':'ENSG00000140675','SLC5A1':'ENSG00000100170','NPPA':'ENSG00000175206','PDZK1IP1':'ENSG00000162366','TNNT2':'ENSG00000118194','GAPDH':'ENSG00000111640'}
med=pd.DataFrame({g:{r['tissueSiteDetailId']:r['median'] for r in load(g+'_tpm')['data']} for g in list(genes)[:4]});med.to_csv(out/'GTEx_all_tissue_medians.tsv',sep='\t'); print('GTEx ranks and selected tissues\n',med.sort_values('SLC5A2',ascending=False).head(10).to_string());print(med.loc[med.index.str.contains('Kidney|Heart|Liver|Pancreas|Muscle|Small_Intestine')].to_string());print('cortex divided by LV median SLC5A2',med.loc['Kidney_Cortex','SLC5A2']/med.loc['Heart_Left_Ventricle','SLC5A2'])
rows=[]
for f in sorted(p.glob('*_*.json')):
 g,t=f.stem.split('_',1)
 if g not in genes:continue
 x=np.array(load(f.name)['data'][0]['data']); rows.append([g,t,len(x),sum(x==0),sum(x>=1),*np.quantile(x,[0,.25,.5,.75,.95,1])]);
gt=pd.DataFrame(rows,columns='gene tissue N N_zero N_ge_1 min q25 median q75 q95 max'.split()); print(gt.to_string(index=False)); gt.to_csv(out/'GTEx_sample_summary.tsv',sep='\t',index=False)
with zipfile.ZipFile(p/'hpa_rna') as z:
 d=pd.read_csv(z.open(z.namelist()[0]),sep='\t'); d=d[d['Gene'].isin(genes.values())].pivot(index='Cell type',columns='Gene name',values='nCPM');d.to_csv(out/'HPA_celltype_expression.tsv',sep='\t');print(d.loc[d.index.str.contains('proximal tubule|cardiomyocytes|enterocytes|hepatocytes|distal convoluted tubule')].to_string()); print('top cells SLC5A2\n',d['SLC5A2'].nlargest(8))
with gzip.open(p/'GSE141910_series_matrix.txt.gz','rt') as m:
 metadata={}
 for l in m:
  if not l.startswith('!Sample_'):continue
  k,*vals=next(csv.reader([l],delimiter='\t')); k=k[8:]
  if k=='characteristics_ch1':k,vals=vals[0].split(': ')[0].lower(), [x.partition(': ')[2] for x in vals]
  if k in ('geo_accession','etiology','sex','race','age'):metadata[k]=vals
 m=pd.DataFrame(metadata).set_index('geo_accession')
 print('GEO etiology counts',m.etiology.value_counts().to_dict()); print('GEO metadata',m.head().to_string())
 cols={v:g for g,v in genes.items()}; data={}
 with tarfile.open(p/'MAGNet.tar') as t:
  for member in t:
   if not member.name.endswith('.csv.gz'):continue
   accession=member.name.split('_')[0]; data[accession]={}
   with gzip.open(t.extractfile(member),'rt') as f:
    for s,x in csv.reader(f):
     if s in cols:data[accession][cols[s]]=float(x)
 d=m.join(pd.DataFrame.from_dict(data,orient='index')).reset_index();d.to_csv(out/'MAGNet_target_panel.tsv',sep='\t',index=False);print('GEO missing data',d.isna().sum().to_dict());print('GEO summaries\n',d.groupby('etiology')[[g for g in genes if g in d]].agg(['count','median','min','max']).round(3).to_string());
 d=d[d.etiology.isin(['Dilated cardiomyopathy (DCM)','Non-Failing Donor'])].copy();print('DCM/donor labels/ages',d.etiology.value_counts().to_dict());
 d['case']=(d.etiology=='Dilated cardiomyopathy (DCM)').astype(int);d.age=pd.to_numeric(d.age,errors='coerce')
 for g in genes:
  if g not in d or d[g].notna().sum()<10: continue
  for f in (f'{g} ~ case', f'{g} ~ case + age + C(sex) + C(race)'):
   res=smf.ols(f,d).fit(cov_type='HC3');print('GEO model',f,'N',int(res.nobs),'case diff',res.params['case'],'CI',res.conf_int().loc['case'].tolist(),'p',res.pvalues['case'])
