import json
from pathlib import Path
import pandas as pd
ROOT=Path('/app/analysis')
seq=''.join(line.strip() for line in open(ROOT/'raw/uniprot/Q2M2I8_AAK1.fasta') if not line.startswith('>'))
pep=pd.read_csv(ROOT/'raw/pride/Baricitinib_txt/peptides.txt',sep='\t',low_memory=False)
x=pep[pep['Gene names'].astype(str).str.split(';').apply(lambda v:'AAK1' in v)].copy()
x=x[x['Unique (Proteins)']=='yes'].copy()
rows=[]
for _,r in x.iterrows():
 s=r['Sequence']; pos=[]; start=0
 while True:
  i=seq.find(s,start)
  if i<0: break
  pos.append(i+1); start=i+1
 rows.append({'sequence':s,'positions':' ; '.join(map(str,pos)),'in_kinase_29_345':any(29<=p<=345 for p in pos),'intensity_dmso':r['Intensity DMSO']})
out=pd.DataFrame(rows)
out.to_csv(ROOT/'tables/baricitinib_AAK1_unique_peptide_positions.tsv',sep='\t',index=False)
summary={'canonical_length':len(seq),'kinase_domain':[29,345],'unique_peptides':len(out),'unique_peptides_in_kinase_domain':int(out.in_kinase_29_345.sum()),'unique_peptides_outside_kinase_domain':int((~out.in_kinase_29_345).sum()),'dmso_detected_unique_peptides':int((out.intensity_dmso>0).sum()),'dmso_detected_unique_peptides_in_kinase_domain':int(((out.intensity_dmso>0)&out.in_kinase_29_345).sum())}
print(json.dumps(summary,indent=1)); print(out.sort_values('intensity_dmso',ascending=False).to_string(index=False))
open(ROOT/'tables/baricitinib_AAK1_peptide_domain_summary.json','w').write(json.dumps(summary,indent=1))
