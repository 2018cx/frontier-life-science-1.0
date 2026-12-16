from pathlib import Path
import csv,io
from zipfile import ZipFile
import numpy as np
import pandas as pd
import statsmodels.formula.api as sm
raw=Path('/app/data/raw'); out=Path('/app/analysis/tables')
markers=['RBFOX3','SNAP25','SYT1','SLC17A7','GAD1']; syms=['MAPT','PDE5A']+markers
with ZipFile(raw/'allen_rna.zip') as z:
 sample=pd.read_csv(z.open('columns-samples.csv')); annotation=pd.read_csv(z.open('rows-genes.csv'),low_memory=False)
 sub=annotation[annotation.gene_symbol.isin(syms)].copy(); print(sub[['gene_id','gene_entrez_id','gene_symbol']].to_string(index=False)); assert set(sub.gene_symbol)==set(syms) and sub.gene_symbol.is_unique
 mapping=dict(zip(sub.gene_id.astype(str),sub.gene_symbol)); models=[]
 for kind in ['normalized','unnormalized']:
  reader=csv.reader(io.TextIOWrapper(z.open('fpkm_table_'+kind+'.csv'))); ids=next(reader)[1:]; vals={}
  for line in reader:
   if line[0] in mapping: vals[mapping[line[0]]]=np.asarray(line[1:],float)
   if len(vals)==len(syms): break
  vals=pd.DataFrame(vals,index=pd.Index(np.asarray(ids,int),name='rnaseq_profile_id')); assert len(vals)==len(sample) and len(vals.columns)==len(syms) and vals.notna().all().all()
  d=pd.read_csv(raw/'allen_donors.csv'); m=pd.read_csv(raw/'allen_metrics.csv');
  x=sample.merge(vals,left_on='rnaseq_profile_id',right_index=True,validate='one_to_one').merge(d,on='donor_id',validate='many_to_one').merge(m,on=['donor_id','structure_acronym','structure_id'],validate='one_to_one'); print(kind,x[syms].describe().round(3).to_string());
  x=x[x.structure_acronym!='FWM'].copy(); assert (x[syms]>-1).all().all();
  x['dx']=x.dsm_iv_clinical_diagnosis.map({"Alzheimer's Disease Type":'AD','No Dementia':'N'}).fillna('Other'); x['age_num']=x.age.replace({'90-94':'92','95-99':'97','100+':'100'}).astype(float); x['tbi']=(x.ever_tbi_w_loc=='Y').astype(int);
  for s in syms: x['l_'+s]=np.log2(1+x[s]);
  x['neuronal_marker_score']=x[['l_'+s for s in markers]].mean(axis=1); x['l_AT8']=np.log2(x.ihc_at8)
  b='C(dx, Treatment(reference="N")) + age_num + C(sex) + C(structure_acronym) + tbi'
  for label,y,rhs,v in [('AD','l_MAPT',b,'C(dx, Treatment(reference="N"))[T.AD]'),('AD+markers','l_MAPT',b+' + neuronal_marker_score','C(dx, Treatment(reference="N"))[T.AD]'),('AT8','l_MAPT',b+' + l_AT8','l_AT8'),('AT8+markers','l_MAPT',b+' + l_AT8 + neuronal_marker_score','l_AT8'),('AT8 adjusted for MAPT and markers','l_AT8',b+' + l_MAPT + neuronal_marker_score','C(dx, Treatment(reference="N"))[T.AD]')]:
   f=sm.ols(y+' ~ '+rhs,x).fit(cov_type='cluster',cov_kwds={'groups':x.donor_id},use_t=True); models.append([kind,label,len(x),x.donor_id.nunique(),f.params[v],*f.conf_int().loc[v],f.pvalues[v]]);
res=pd.DataFrame(models,columns=['matrix','model','samples','donors','log2_coef','log2_low','log2_high','p']); print(res.to_string(index=False)); res.to_csv(out/'allen_rna.tsv',sep='\t',index=False,float_format='%.8g')
