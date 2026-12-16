from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import protein_letters_3to1
import json,re,collections
arr=json.load(open('analysis/clinvar_pathogenic.json'))
# ClinVar p.position extract
positions=collections.Counter(); examples=collections.defaultdict(list)
for x in arr:
 m=re.search(r'\(p\.([A-Z][a-z]{2})(\d+)',x.get('name') or '')
 if m: positions[int(m.group(2))]+=1; examples[int(m.group(2))].append(x['name'])
print('protein-position records',sum(positions.values()),'unique positions',len(positions),'range',min(positions),max(positions))
print('hotspot counts',sorted(positions.items(),key=lambda x:-x[1])[:15])
# coordinate mapping chain A sequence resnos from PDB; signal peptide offset baseline infer check residue 47 against UniProt primary sequence
s=MMCIFParser(QUIET=True).get_structure('g','analysis/3S5Y.cif')[0]['A']
seq=''.join(protein_letters_3to1.get(r.resname.title(),'X') for r in s if r.id[0]==' ')
print('PDB seq len',len(seq),'first',seq[:40]); print('residue 47',s[47].resname)
print('site variant examples',[(p,positions[p],examples[p][:2]) for p in sorted(positions) if p in [47,92,93,134,142,168,170,203,207,227,231]])
