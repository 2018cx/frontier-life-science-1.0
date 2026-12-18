from pathlib import Path
import pandas as pd, re, json
import numpy as np
raw=Path('/app/analysis/raw')
out=Path('/app/analysis/results')
profile=pd.read_csv(raw/'OmicsProfiles.csv')
profile=profile[profile.Datatype.isin(['wes','wgs'])]
models=pd.read_csv(raw/'Model.csv')
maf=pd.read_csv(raw/'OmicsSomaticMutationsMAFProfile.maf',sep='\t')
e=maf[maf.Hugo_Symbol.eq('EGFR')].merge(profile[['ProfileID','ModelID','Datatype']],left_on='Tumor_Sample_Barcode',right_on='ProfileID')
# Codons 744-761 cover canonical kinase beta3-alphaC loop exon19 in-frame deletion,
# including unusual indels, without treating frame-shifts as activating.
e['Protein_Change']=e.Protein_Change.fillna('')
e=e.assign(canonical_l858r=e.Protein_Change.eq('p.L858R'))
pos=e.Protein_Change.str.extract(r'^p\.[A-Z][a-z]*(\d+)',expand=False)
pos=pd.to_numeric(pos,errors='coerce')
e=e.assign(canonical_exon19=e.Variant_Classification.eq('In_Frame_Del') & pos.between(744,761))
# Resolve duplicate sequencing sources within model, preserving exact raw variant records.
g=e.groupby('ModelID').agg(exon19=('canonical_exon19','any'),L858R=('canonical_l858r','any'),EGFR_records=('Protein_Change',lambda x:';'.join(sorted(set(x))))).reset_index()
g=g.assign(activating=g.exon19|g.L858R,variant_class=lambda x:x.exon19.map({True:'ex19del',False:'other'})+np.where(x.L858R,'/L858R',''))
g=models.merge(g,on='ModelID',how='left')
for k in ['exon19','L858R','activating']:g[k]=g[k].fillna(False)
g['variant_class']=np.where(g.exon19,'exon19del',np.where(g.L858R,'L858R',np.where(g.EGFR_records.notna(),'other/WT','not_called')))
g['primary_parent']=~g.ModelID.isin(['ACH-000029','ACH-002333'])
g['in_DepMap_CRISPR']=g.ModelID.isin(pd.read_csv(raw/'CRISPRGeneEffect.csv',index_col=0).index)
g.to_csv(out/'depmap_egfr_genotypes.tsv',sep='\t',index=False)
print('Models with canonical calls:')
print(g[g.activating][['ModelID','CellLineName','OncotreeSubtype','Exon19' if False else 'exon19','L858R','EGFR_records','primary_parent','in_DepMap_CRISPR']].to_string(index=False))
print('\nSequencing profile dedup: MAF has',len(maf),'rows; EGFR profile keys',e.ProfileID.nunique())
