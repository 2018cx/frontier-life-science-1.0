from pathlib import Path
import pandas as pd
root=Path('/app/analysis/evidence'); sample=pd.read_excel(root/'samples_list.xlsx'); rows=[]
for n,k in [('210924_ankle_n84_allnew_prot.xlsx','explant media'),('211018_ankle_n16_extracts_prot.xlsx','cartilage extract')]:
 p=pd.read_excel(root/n); d=p.loc[p.Accession.eq('P25774'),['Accession','Gene Symbol','# Unique Peptides','Coverage [%]','# PSMs']].copy(); s=sample[sample.characteristics.eq(k)]; d['material']=k; d['samples']=len(s); d['donors']=s['biol. replicate (donor)'].nunique();rows.append(d)
r=pd.concat(rows);r.to_csv('/app/analysis/tables/PXD032213_CTSS_protein_ID.tsv',sep='\t',index=False);print(r.to_string(index=False))
