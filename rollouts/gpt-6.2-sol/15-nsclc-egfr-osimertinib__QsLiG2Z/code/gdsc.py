from pathlib import Path
import pandas as pd,numpy as np,openpyxl
from scipy.stats import mannwhitneyu,spearmanr
p=Path('data/raw');o=Path('analysis/tables');
z=pd.read_csv(p/'sanger_drugs.csv',usecols=['DRUG_ID','DRUG_NAME','INCHI_KEY'] if 'INCHI_KEY' in pd.read_csv(p/'sanger_drugs.csv',nrows=0) else ['DRUG_ID','DRUG_NAME']);print(z[z.DRUG_NAME.str.lower().eq('osimertinib')].to_string(index=False)); wb=openpyxl.load_workbook(p/'gdsc2_fits.xlsx',read_only=True,data_only=True);r=wb.active.values; keys=next(r); idx=keys.index('DRUG_ID'); names=['AUC','LN_IC50','MIN_CONC','MAX_CONC','RMSE']; q=pd.DataFrame((z for z in r if z[idx]==1919),columns=keys);print('GDSC2 osimertinib rows',len(q),'results',q.NLME_RESULT_ID.value_counts().to_dict());
q=q[['SANGER_MODEL_ID','CELL_LINE_NAME','NLME_RESULT_ID']+names];m=pd.read_csv(o/'cohort_24q4.tsv',sep='\t');s=pd.read_csv(p/'model_list_20261013.csv',usecols=['BROAD_ID','model_id']).dropna(subset='BROAD_ID');s=s[~s.BROAD_ID.duplicated(keep=False)];m=m.merge(s,left_on='ModelID',right_on='BROAD_ID',validate='one_to_one'); x=q.merge(m,left_on='SANGER_MODEL_ID',right_on='model_id',validate='many_to_one');x.to_csv(o/'gdsc2_osimertinib_luad.tsv',sep='\t',index=False);print('matched result counts',x.NLME_RESULT_ID.value_counts().to_dict(),'bounds',x[['MIN_CONC','MAX_CONC']].value_counts().to_dict());print('matched mutant models',x[x.group.isin(['ex19del','L858R'])][['CellLineName','group','T790M']+names].round(4).to_string(index=False));
x=x.sort_values('ModelID').groupby(['PatientID','group'],as_index=False).agg({k:'median' for k in names});w=x[x.group.eq('WT')];
for g in ['ex19del','L858R','both']:
 a=x[x.group.isin(['L858R','ex19del'] if g=='both' else [g])];
 for k in ['AUC','LN_IC50']:
  b=mannwhitneyu(a[k],w[k],alternative='less',method='exact');print(g,k,len(a),len(w),a[k].median(),w[k].median(),1-b.statistic/len(a)/len(w),b.pvalue)
