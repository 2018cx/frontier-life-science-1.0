#!/usr/bin/env python3
from pathlib import Path
import pandas as pd,numpy as np,re,json
ROOT=Path('/app');root=ROOT/'data/raw/pride';out=ROOT/'analysis/tables';out.mkdir(exist_ok=True,parents=True)
df=pd.read_csv(root/'proteinGroups.txt',sep='\t')
p=pd.read_csv(root/'peptides.txt',sep='\t')
print('protein groups',len(df),'peptide rows',len(p))
for name,row in df[df['Gene names'].fillna('').str.contains('PKLR|PKM|GAPDH')].iterrows():
 print('\nPG',name,'proteinIDs',row['Protein IDs'],'genes',row['Gene names'],'names',row['Protein names'])
 key='Gene names'
 for column in ['Majority protein IDs','Protein names','Number of proteins','Peptides','Razor + unique peptides','Unique peptides','Sequence coverage [%]','Mol. weight [kDa]','Sequence length','PEP','Reverse','Contaminant']:
  print(column,row.get(column))
 print('Lfq',{c:row[c] for c in df.columns if c.startswith('LFQ intensity ')})
 print('MSMS',{c:row[c] for c in df.columns if c.startswith('MS/MS Count ') and c.count('/')==1})
 print('peptide counts',{c:row[c] for c in df.columns if c.startswith('Razor + unique peptides Hb') and not '_F' in c})
# strict no reverse/contaminants and actual correct accession P30613
clean=df[df.Reverse.isna()&df.Contaminant.isna()&df['Only identified by site'].isna()].copy()
print('clean groups',len(clean))
assert any(clean['Protein IDs'].astype(str).str.contains('P30613'))
sel=clean[clean['Gene names'].fillna('').str.fullmatch('PKLR|PKM|GAPDH')]
selectedcols=['Protein IDs','Gene names','Protein names','Number of proteins','Peptides','Razor + unique peptides','Unique peptides','Sequence coverage [%]','Unique sequence coverage [%]','PEP','Reverse','Contaminant']+[c for c in clean.columns if c.startswith('LFQ intensity ') or c.startswith('MS/MS Count ') and c.count('/')==1]
sel['Protein IDs'].to_csv(out/'erythrocyte_proteome_PKLR_accessions.csv',index=False,header=False)
sel[selectedcols].to_csv(out/'erythrocyte_proteome_selected_proteinGroups.csv',index=False)
if 'P30613' in ' '.join(sel['Protein IDs'].tolist()):print('PKLR direct identification found')
pept=p[p['Protein group IDs'].fillna('').astype(str).apply(lambda v:bool(set(str(v).split(';'))&set(sel.index.astype(str))))]
# Easier unambiguous link directly from protein accessions and genes.
pept=p[p['Proteins'].fillna('').str.contains('P30613')|p['Gene names'].fillna('').str.fullmatch('PKLR')].copy()
pept[['Sequence','Proteins','Leading razor protein','Gene names','Protein names','Unique (Groups)','Unique (Proteins)','Start position','End position','PEP','Score','Reverse','Contaminant']].to_csv(out/'erythrocyte_proteome_PKLR_peptides.csv',index=False)
print('\nPKLR PEPTIDES',len(pept))
print(pept[['Sequence','Proteins','Leading razor protein','Gene names','Unique (Groups)','Unique (Proteins)','Start position','End position','PEP','Rating' if 'Rating' in pept.columns else 'Score','Reverse','Contaminant']].to_string(index=False))
for g in ['PKLR','PKM','GAPDH']:
 gr=clean[clean['Gene names']==g]
 if len(gr):
  y=[[r['Protein IDs'],r['Unique peptides'],r['Razor + unique peptides'],r['Sequence coverage [%]'],r['PEP']] for _,r in gr.iterrows()]
  print('PROTEIN DETECTION',g,y)
# Compare protein rank against entire same-library dataset, not absolute molecules/cell.
ints=clean[[c for c in df.columns if c.startswith('LFQ intensity Hb_') and '_F' not in c]]
for c in ints:
 valid=clean[ints[c]>0]
 print('INTENSITY_RANK',c,'detected',len(valid),'PKLR present', (clean.loc[valid.index,'Gene names']=='PKLR').sum())
 for g in ['PKLR','PKM','GAPDH']:
  s=clean[clean['Gene names']==g]
  if len(s):
   intensity=s.iloc[0][c]
   print(c,g,'LFQ',intensity,'percentile', 100*float((valid[c]<=intensity).mean()))
# Boolean types in pandas depend on the '+' strings; print them without assuming numeric truth.
print('peptide PEP threshold 0.01 n',sum(pept.PEP<.01),'below 0.05 n',sum(pept.PEP<.05))
# A protein-group identification has group-unique peptides, not necessarily all unique to UniProt accession P30613.
for labels,series in [('Unique (Groups)',pept['Unique (Groups)']),('Unique (Proteins)',pept['Unique (Proteins)'])]:
 print(labels,series.value_counts().to_dict())
