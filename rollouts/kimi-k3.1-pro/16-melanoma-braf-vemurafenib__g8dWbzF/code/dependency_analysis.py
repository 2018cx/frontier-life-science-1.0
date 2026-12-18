from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

models=pd.read_csv('/app/data/depmap_Model.csv')
profiles=pd.read_csv('/app/data/depmap_OmicsProfiles.csv').query('Datatype in ["wes","wgs"]')
variant_cols=['Hugo_Symbol','Protein_Change','Tumor_Sample_Barcode','Start_Position','Reference_Allele','Tumor_Seq_Allele2','Variant_Classification']
variants=pd.read_csv('/app/data/depmap_OmicsSomaticMutationsMAFProfile.maf',sep='\t',usecols=variant_cols).query('Hugo_Symbol=="BRAF"')
variants=variants.merge(profiles[['ProfileID','ModelID']],left_on='Tumor_Sample_Barcode',right_on='ProfileID',validate='many_to_one')
print('Mutation joining')
print('all BRAF calls',len(variants),'unique profiles',variants.ProfileID.nunique(),'unique models',variants.ModelID.nunique())
print('V600E allele coding',variants[variants.Protein_Change.eq('p.V600E')][['Reference_Allele','Tumor_Seq_Allele2']].value_counts().to_dict())
positive=variants[variants.Protein_Change.eq('p.V600E')].ModelID.unique()
other=set(variants[~variants.Protein_Change.isna()].ModelID)-set(positive)
print('V600E codes',variants[variants.Protein_Change.eq('p.V600E')].Protein_Change.value_counts().to_dict(),'unique models',len(positive))
cols=Path('/app/data/depmap_CRISPRGeneEffect.csv').open().readline().strip().split(',')
ix=[cols.index('BRAF (673)'),cols.index('KRAS (3845)'),cols.index('MAP2K1 (5604)'),cols.index('RAF1 (5894)')]
e=pd.read_csv('/app/data/depmap_CRISPRGeneEffect.csv',usecols=[0]+ix,index_col=False)
e.columns=['ModelID']+[c.split(' (')[0] for c in e.columns[1:]]
e=e.merge(models[['ModelID','PatientID','CellLineName','StrippedCellLineName','OncotreePrimaryDisease','OncotreeSubtype','COSMICID','EngineeredModel']])
e['V600E']=e.ModelID.isin(positive)
e['other_BRAF_call']=e.ModelID.isin(other)
e.to_csv('/app/analysis/depmap_braf_effect_annotated.csv',index=False)

# Per-model quality checks and independent reference distributions.
ess=pd.read_csv('/app/data/depmap_AchillesCommonEssentialControls.csv')
non=pd.read_csv('/app/data/depmap_AchillesNonessentialControls.csv')
print('control table columns',ess.columns.tolist(),non.columns.tolist())
print('control table example',ess.head().to_dict('records'),non.head().to_dict('records'))
qc=pd.read_csv('/app/data/depmap_AchillesScreenQCReport.csv')
print('QC',qc.shape,qc.PassesQC.value_counts(dropna=False).to_dict(),qc.Library.value_counts().to_dict())

mel=e[(e.OncotreePrimaryDisease=='Melanoma') & ~e.EngineeredModel.notna()].copy()
# Empty engineered model fields are the ordinary, non-engineered models; all are retained.
mel=e[(e.OncotreePrimaryDisease=='Melanoma')].copy()
print('Melanoma N',len(mel),'V600E',mel.V600E.sum(),'other labelled BRAF variant',mel.other_BRAF_call.sum())
print(mel[['ModelID','CellLineName','V600E','other_BRAF_call','EngineeredModel','BRAF']].sort_values('BRAF').to_string(index=False))
print('V600E lines\n',mel[mel.V600E][['ModelID','CellLineName','PatientID','StrippedCellLineName','BRAF']].to_string(index=False))
# Patients may contribute independent biological-state lines; collapse main test at patient level.
print('patients',mel.PatientID.nunique(),'models',len(mel))
patient=mel.groupby('PatientID').agg(BRAF=('BRAF','mean'), KRAS=('KRAS','mean'), MAP2K1=('MAP2K1','mean'), RAF1=('RAF1','mean'), V600E=('V600E','max'), CellLineName=('CellLineName',lambda s:';'.join(s))).reset_index()
print('patient count',patient.V600E.value_counts().to_dict())

def summarize(frame,group,targets,label):
 rows=[]
 for target in targets:
  a=frame.loc[frame[group],target].dropna();b=frame.loc[~frame[group],target].dropna()
  test=mannwhitneyu(a,b,alternative='less')
  rows.append(dict(analysis=label,target=target,n_pos=len(a),n_neg=len(b),median_pos=a.median(),median_neg=b.median(),mean_pos=a.mean(),mean_neg=b.mean(),delta_median=a.median()-b.median(),mannwhitney_p=test.pvalue))
 return pd.DataFrame(rows)
res=pd.concat([summarize(mel,'V600E',['BRAF','RAF1','KRAS','MAP2K1'],'melanoma_models'),summarize(patient,'V600E',['BRAF','RAF1','KRAS','MAP2K1'],'melanoma_patient_collapsed')])
print('\nContrasts\n',res.to_string(index=False))
res.to_csv('/app/analysis/dependency_contrasts.csv',index=False)
print('BRAF thresholds in melanoma')
for cut in [-1,-0.5]:
 print(cut,mel.groupby('V600E').BRAF.apply(lambda a:pd.Series({'n':a.notna().sum(),'depleted':(a<cut).sum(),'fraction':(a<cut).mean()})).to_string())

print('\nWhole-gene empirical null, same melanoma mutant/control contrast')
records=[]
# The first pass uses a memory-efficient row-by-row test implementation.
A=e[e.OncotreePrimaryDisease.eq('Melanoma')].ModelID.tolist()
rows=pd.read_csv('/app/data/depmap_CRISPRGeneEffect.csv',index_col=False)
rows=rows.rename(columns={rows.columns[0]:'ModelID'}).set_index('ModelID').loc[A]
pos=mel.set_index('ModelID').loc[A].V600E.to_numpy()
print('matrix',rows.shape,'positive',pos.sum(),'negative',(~pos).sum())
from scipy.stats import rankdata
ranked=rows.rank(axis=0,method='average')
n1=int(pos.sum());n0=int((~pos).sum())
U=ranked.loc[pos].sum()-n1*(n1+1)/2
z=(U-n1*n0/2)/np.sqrt(n1*n0*(n1+n0+1)/12)
from scipy.stats import norm
p=norm.cdf(z.to_numpy())
values=rows.to_numpy()
dif=np.nanmedian(values[pos],axis=0)-np.nanmedian(values[(~pos)],axis=0)
for j,g in enumerate(rows.columns):
 records.append((g,dif[j],U[g],p[j]))
emp=pd.DataFrame(records,columns=['gene','delta_median','U','normal_approx_one_sided_p'])
emp['bh_q']=multipletests(emp.normal_approx_one_sided_p,method='fdr_bh')[1]
emp['rank_difference']=emp.delta_median.rank(method='min')
emp['rank_less_mutant']=emp.normal_approx_one_sided_p.rank(method='min')
print(emp[emp.gene.str.startswith(('BRAF (','RAF1 (','MAP2K1 (','KRAS ('))].to_string(index=False))
print('top 15 depletions in mutant lines\n',emp.sort_values('delta_median').head(15).to_string(index=False))
emp.to_csv('/app/analysis/dependency_whole_matrix.csv',index=False)
