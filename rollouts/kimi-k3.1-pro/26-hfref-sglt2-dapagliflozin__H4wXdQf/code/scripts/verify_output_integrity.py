from Bio.PDB import MMCIFParser
import numpy as np,pandas as pd,json
c=MMCIFParser(QUIET=True).get_structure('','/app/analysis/raw/8HEZ.cif')[0]['A']
res=next(r for r in c if r.resname=='LE6');other=next(r for r in c if r.resname=='NA')
print('Direct minimal Na to LE6 heavy atom distance',min(np.linalg.norm(n.coord-a.coord) for n in other for a in res))
print('Na atom count',sum(1 for r in c if r.resname=='NA'), 'Na attrs',len(other))
d=pd.read_csv('/app/analysis/tables/8HEZ_contacts.tsv',sep='\t')
hb=d[d.hbond_candidate_3_5A][['residue','aa','protein_atom','protein_element','ligand_atom','ligand_element','distance_A']].sort_values('distance_A')
hb.to_csv('/app/analysis/tables/8HEZ_hbond_candidates.tsv',sep='\t',index=False)
assert len(lB := list(res))==28
assert d[d.contact_4A].residue.nunique()==20
from pathlib import Path
r=Path('/app/proof/report.md').read_text().replace('The sodium is **12.398 Å** to the ligand centroid, >13 Å in closest examples;', 'The sodium is **12.398 Å** to the ligand centroid; its closest ligand heavy-atom approach is 9.952 Å;')
Path('/app/proof/report.md').write_text(r)
print('report bytes',Path('/app/proof/report.md').stat().st_size)
print('script inspect exit count')
