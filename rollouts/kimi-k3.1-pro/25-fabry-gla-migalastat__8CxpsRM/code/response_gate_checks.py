from pathlib import Path
import json,pandas as pd,gemmi,numpy as np
from Bio.Data import IUPACData
from Bio import SeqIO
R=Path('/app');D=R/'data/derived';RAW=R/'data/raw'
v=pd.read_csv(D/'ClinVar_GLA_missense_all.tsv',sep='\t');plp=v[v.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
seq=str(next(SeqIO.parse(RAW/'uniprot_P06280.fasta','fasta')).seq)
assert len(plp)==594 and plp.pos.nunique()==237
assert all(seq[i-1] == x for i,x in zip(plp.pos,plp.ref))
ct=pd.read_csv(D/'GLA_DGJ_contacts_le5_0A.tsv',sep='\t');a=ct[(ct.ligand=='A801')&(ct.protein_chain=='A')&(ct.distance<=5)]
assert sorted(a.position.unique())==[47,92,93,134,142,143,168,170,203,206,207,227,231,266,267]
plps=set(plp.pos.unique());assert len(plps&set(a.position.unique()))==13
proins=[]
for p in ['genomes','exomes']:
 d=pd.read_csv(D/'GLA_ClinVar_vs_gnomAD_exact_simple.tsv',sep='\t')
 y=d[d.group=='P_L'];assert sum(y[f'{p}_present']==1)==({'genomes':6,'exomes':54}[p]);assert sum(d[d.group=='not_P_L'][f'{p}_present']==1)==({'genomes':33,'exomes':63}[p]);proins.append((p,sum(y[f'{p}_AF']>1e-4)))
print('all map checks complete reference numbered:',len(plp),'positions',plp.pos.nunique(),'pocket size',len(a.position.unique()),'P/LP-pocketSites',len(plps&set(a.position.unique())),'counterexamples',proins)
# 3S5Y density/manual verify duplicates separate deposited cannot correction evidence authors conflict explicit avoid term true full independent literature
for p in ['3S5Y','3GXN','1R46','3HG2']:
 b=gemmi.cif.read(str(RAW/f'{p}.cif')).sole_block();t=b.find('_pdbx_poly_seq_scheme.',['mon_id','auth_seq_num','pdb_strand_id']);m=0;c=0
 for i in range(len(t)):
  x=[str(t[i][j]) for j in range(3)]
  if x[2]!='A' or x[1] in ['?','-']:continue
  c+=1;m+=gemmi.find_tabulated_residue(x[0]).one_letter_code.upper()!=seq[int(x[1])-1]
 assert c==390 and m==0,(p,c,m)
 print(p,'own-author reference mapped',c,'mismatches',m)
assert R.joinpath('proof/report.md').stat().st_size >=200
s=R.joinpath('proof/report.md').read_text()
for expected in ['0.436','0.432','0.291','54.4%','0.657','0.775','1.329','199** at ratio', 'Thirteen of these fifteen','engineered D170A construct','1,200','1,278','1,092','1,290']:
 print('lookup',expected,'count',s.count(expected))
# independent sequence no deductive skip condition direct evidence deposited SDF identical validated audit final only
print('report',len(s.encode()),'bytes','of which structures citations raw',len(json.loads((RAW/'rcsb_DGJ_InChI_key_search.json').read_text())['result_set']),'exact identity hits')
