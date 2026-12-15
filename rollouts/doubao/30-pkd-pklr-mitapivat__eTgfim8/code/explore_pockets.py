import gzip, warnings
warnings.filterwarnings('ignore')
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import PDBParser
import numpy as np
parser=MMCIFParser(QUIET=True)

def load(pid):
    return parser.get_structure(pid, f'/app/data/pdb/{pid}.cif')

def ligand_residues(model, lname):
    out=[]
    for chain in model:
        for res in chain:
            if res.id[0].replace('H_','')==lname or res.get_resname()==lname:
                out.append((chain.id,res))
    return out

def heavy_atoms(res):
    return [a for a in res if a.element!='H']

def res_center(res):
    return np.mean([a.coord for a in heavy_atoms(res)],axis=0)

for pid,lname in [('9WDO','WV2'),('8XFD','WV2'),('14CK','WV2'),('9WEZ','AFP'),('9W81','A1EVM')]:
    s=load(pid); m=next(s.get_models())
    ligs=ligand_residues(m,lname)
    print(f'== {pid} {lname}: {len(ligs)} ligand copies; chains {sorted(set(c for c,_ in ligs))}')
    # protein residue numbering range
    prot=[r for c in m for r in c if r.id[0]==' ']
    nums=sorted(r.id[1] for r in prot)
    print('   protein residue range:', nums[0],'-',nums[-1], 'count', len(nums))
    c0,res0=ligs[0]
    print('   ligand0 center:', np.round(res_center(res0),2), 'natoms', len(heavy_atoms(res0)))
    # contacts
    contacts={}
    for la in heavy_atoms(res0):
        for chain in m:
            for r in chain:
                if r.id[0]!=' ': continue
                for a in r:
                    if a.element=='H': continue
                    d=np.linalg.norm(a.coord-la.coord)
                    if d<=4.5:
                        contacts.setdefault((chain.id,r.id[1],r.get_resname()),[]).append(d)
    summary=sorted(((k,min(v),len(v)) for k,v in contacts.items()), key=lambda x:x[1])
    print('   contacting residues (chain, pos, aa, minDist, nContacts):')
    for k,md,n in summary:
        print('    ',k, round(md,2), n)
