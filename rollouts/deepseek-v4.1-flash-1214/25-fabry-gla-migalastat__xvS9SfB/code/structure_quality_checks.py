from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
import json,re
P=PDBParser(QUIET=True); out={}
for pdb in ['3S5Y','3TV8','3GXN']:
    lines=open(f'/app/analysis/{pdb}.pdb').read().splitlines()
    s=P.get_structure(pdb,f'/app/analysis/{pdb}.pdb'); c=s[0]['A']
    seq={r.id[1]:seq1(r.resname) for r in c if r.id[0]==' '}
    dg=[r for r in c if r.resname=='DGJ']
    out[pdb]={'title':next((x[10:].strip() for x in lines if x.startswith('TITLE')),''),
              'resolution':next((x.split()[-2] for x in lines if x.startswith('REMARK   2 RESOLUTION.') and len(x.split())>3),None),
              'mutations':[x for x in lines if x.startswith('SEQADV') and 'MUTATION' in x],
              'residues_32_429_present':sum(i in seq for i in range(32,430)),
              'missing_residues':[i for i in range(32,430) if i not in seq],
              'DGJ_chain_A_atom_occupancies':sorted(set(a.occupancy for r in dg for a in r)),
              'DGJ_chain_A_atoms':sum(1 for r in dg for a in r)}
json.dump(out,open('/app/analysis/structure_quality_checks.json','w'),indent=2)
print(json.dumps(out,indent=2))
