from pathlib import Path
import pandas as pd,numpy as np
from scipy import stats
raw=Path('/app/analysis/raw');out=Path('/app/analysis/results')
meta=pd.read_csv(raw/'PRISM_secondary_replicate_treatment_info.csv')
o=meta[(meta.name=='osimertinib')&(meta.screen_id=='MTS010')]
vehicles=meta[(meta.screen_id=='MTS010')&meta.perturbation_type.str.contains('vehicle',case=False,na=False)]
print('osimertinib wells',len(o),'batches',o.detection_plate.nunique(),'vehicle wells',len(vehicles))
assert set(o.detection_plate) <= set(vehicles.detection_plate), 'no unpaired batches'
columns=['Unnamed: 0']+o.column_name.tolist()+vehicles.column_name.tolist()
x=pd.read_csv(raw/'PRISM_secondary_mfi.csv',index_col='Unnamed: 0',usecols=lambda c:c in columns)
lines=pd.read_csv(raw/'PRISM_secondary_cell_line_info.csv',index_col='row_name').dropna(subset=['depmap_id','ccle_name']);lines['row_name']=lines.index
assert len(o)==38
positive=o[o.detection_plate.str.contains('_P4')].copy()
assert len(positive)==24 and positive.dose.nunique()==8 and positive.detection_plate.nunique()==3
# Protocol: per-cell-line log2(MFI) relative to median vehicle values of that cell on same detection plate.
rows=[]
for row in x.index:
 if row not in lines.row_name.values:continue
 for _,well in positive.iterrows():
  paired=vehicles[vehicles.detection_plate==well.detection_plate].column_name
  print("DEBUG", row, well.column_name, len(paired), flush=True)
  vehicle_vector=x.loc[row,paired].dropna().astype(float)
  vehicle=vehicle_vector.median()
  if not np.isfinite(vehicle) or vehicle<=0:continue
  observation=float(x.loc[row,well.column_name])
  rows.append(dict(PRISM_row=row,DepMap_ID=lines.loc[row,'depmap_id'],ccle_name=lines.loc[row,'ccle_name'],primary_tissue=lines.loc[row,'primary_tissue'],tertiary_tissue=lines.loc[row,'tertiary_tissue'],passed_str_profiling=lines.loc[row,'passed_str_profiling'],detection_plate=well.detection_plate,dose_uM=well.dose,drug_MFI=observation,vehicle_median_MFI=vehicle,n_vehicle_wells=vehicle_vector.notna().sum(),log2FC_vs_vehicle=np.log2((observation+1)/(vehicle+1))))
r=pd.DataFrame(rows)
r.to_csv(out/'PRISM_osimertinib_raw_vehicle_lfc.tsv',sep='\t',index=False)
summary=r.groupby(['DepMap_ID','ccle_name','primary_tissue','tertiary_tissue','dose_uM']).agg(log2FC=('log2FC_vs_vehicle','mean'),median_lfc=('log2FC_vs_vehicle','median'),sd_lfc=('log2FC_vs_vehicle','std'),replicates=('log2FC_vs_vehicle','count')).reset_index()
summary.to_csv(out/'PRISM_osimertinib_line_doses.tsv',sep='\t',index=False)
print('full PR500 triplicates',r.DepMap_ID.nunique(),'complete line/dose/replicates',summary.replicates.value_counts().to_dict())
# Define classes same rules as genotype audit
models=pd.read_csv(out/'depmap_egfr_genotypes.tsv',sep='\t');summary=summary.merge(models[['ModelID','activating','exon19','L858R','OncotreeSubtype','CellLineName','EngineeredModel','primary_parent']],how='left',left_on='DepMap_ID',right_on='ModelID')
summary['strict_LUAD']=summary.OncotreeSubtype.eq('Lung Adenocarcinoma')
summary.to_csv(out/'PRISM_DepMap_genotyped_line_doses.tsv',sep='\t',index=False)
# Pre-specified 0.625 uM point, not effect-selected IC50; LUAD strict subtype only.
# Summary compares against LUAD controls (canonical negative via WES/WGS calls); same condition per batch.
for dose in [0.15625,0.625,2.5]:
 d=summary[(summary.dose_uM==dose)&summary.strict_LUAD&summary.primary_parent&summary.replicates==3]
 a=d[d.activating].log2FC.dropna();b=d[~d.activating].log2FC.dropna()
 if len(a):
  u=stats.mannwhitneyu(a,b,alternative='less');t=stats.ttest_ind(a,b,equal_var=False)
  print('dose',dose,'canonical n',len(a),'noncanonical n',len(b),'means log2',a.mean(),b.mean(),'MW',u.pvalue,'Welch',t.pvalue)
  print(d[d.activating][['CellLineName','log2FC','replicates','exon19','L858R']].to_string(index=False))
for n in ['HCC827_LUNG','PC14_LUNG','NCIH1975_LUNG','NCIH1650_LUNG']:
 print('\n',n);print(summary[summary.ccle_name==n][['dose_uM','log2FC','sd_lfc','replicates']].to_string(index=False))
