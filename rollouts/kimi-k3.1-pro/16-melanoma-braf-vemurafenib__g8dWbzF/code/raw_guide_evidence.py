from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

D=Path('/app/data');A=Path('/app/analysis')
guides=pd.read_csv(D/'depmap_AvanaGuideMap.csv')
seq=pd.read_csv(D/'depmap_ScreenSequenceMap_actual.csv')
models=pd.read_csv(D/'depmap_Model.csv',usecols=['ModelID','PatientID','CellLineName','OncotreePrimaryDisease'])
pos=set(pd.read_csv(A/'v600e_model_ids.csv').ModelID)
essential=set(pd.read_csv(D/'depmap_AchillesCommonEssentialControls.csv').Gene)
nonessential=set(pd.read_csv(D/'depmap_AchillesNonessentialControls.csv').Gene)
braf_guides=guides[guides.Gene.eq('BRAF (673)') & guides.UsedByChronos].sgRNA.tolist()
assert len(braf_guides)==4
# Identify a random stable set of reference guides seen by Chronos from all published controls.
assert essential<=set(guides.Gene) and nonessential<=set(guides.Gene)
ref=guides[guides.Gene.isin(essential|nonessential) & guides.UsedByChronos & (guides.nAlignments==1)]
print('GUIDE COUNTS essential genes',len(essential),'nonessential genes',len(nonessential),'reference guides',len(ref),'BRAF',braf_guides)
print('Map',seq.shape,'duplicate SequenceID',seq.SequenceID.duplicated().sum(),'libraries',seq.Library.value_counts().to_dict())
print('Detailed melanoma model map\n',seq[seq.ModelID.isin(set(models[models.OncotreePrimaryDisease.eq('Melanoma')].ModelID))].merge(models).head(8).to_string(index=False))
raw='/app/data/depmap_AvanaRawReadcounts.csv'
header=pd.read_csv(raw,nrows=0)
column_index={c:i for i,c in enumerate(header.columns)}
# Read only terminal screens with valid mapping; pDNA batches are identified in map.
seq=seq[seq.Library.eq('Avana')].copy()
terminal=seq[seq.ModelID.notna() & seq.PassesQC & ~seq.ExcludeFromCRISPRCombined & seq.SequenceID.isin(header.columns)].copy()
terminal=terminal.merge(models,on='ModelID',validate='many_to_one')
terminal['V600E']=terminal.ModelID.isin(pos)
terminal['Melanoma']=terminal.OncotreePrimaryDisease.eq('Melanoma')
print('Mapped terminal Avana screens',len(terminal),'melanoma',terminal.Melanoma.sum(),'V600E melanoma',(terminal.Melanoma&terminal.V600E).sum())
print(terminal[terminal.Melanoma].groupby(['ModelID','CellLineName','V600E','Days','ScreenID']).size().to_string())
# All pDNA-batches are guides/replicates; one initial-reference per pDNA batch. Batch not known for all terminal samples?
needed=set(terminal.SequenceID)
terminal.to_csv(A/'raw_selected_screen_metadata.csv',index=False)
# pDNA library labels are in sequence naming for terminal only. pDNA columns begin plasmid and must be detected from header.
print('Potential pDNA columns', [c for c in header.columns if any(s in c.lower() for s in ['pdna','plasmid','avana-']) ][:40])
# Subset raw using names to be robust to missing/zero-padded reads.
use=['sgRNA']+terminal.SequenceID.tolist()
selected=[c for c in header.columns if c in use]
counts=pd.read_csv(raw,usecols=selected,index_col=False)
counts=counts.rename(columns={counts.columns[0]:'sgRNA'})
print('Raw subset shape',counts.shape,'first column',counts.columns[0])
allguides=guides.set_index('sgRNA')
counts['Gene']=counts.sgRNA.map(allguides.Gene)
counts.to_csv(A/'raw_melanoma_guides_wide.csv',index=False)
# CPM normalize independently within each terminal screen.  Log delta to a pDNA sample from matching batch or a within-screen nonessential effective-null.
for c in terminal.SequenceID:
 if c not in counts: print('MISSING',c)
if terminal.SequenceID.isin(counts.columns).all():
 norm=np.log2(counts[terminal.SequenceID].div(counts[terminal.SequenceID].sum())*1e6+1)
 norm.insert(0,'sgRNA',counts.sgRNA)
 norm.insert(1,'Gene',counts.Gene)
 norm.to_csv(A/'raw_lcpm_reference_screen_subset.csv',index=False)
