import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
S='/app/data/struct/'
pp=PDBParser(QUIET=True); mp=MMCIFParser(QUIET=True)
s6=pp.get_structure('6F7B', __import__('gzip').open(S+'6F7B.pdb.gz','rt'))
m6=s6[0]; ch6=list(m6.get_chains())[0]
res6=[r for r in ch6.get_residues() if r.get_id()[0]==' ']
auth6=[r.get_id()[1] for r in res6]
cvq=[a for a in m6.get_atoms() if a.get_parent().get_resname()=='CVQ']
def contact_res(atoms, chain):
    out=set()
    for r in chain:
        if r.get_id()[0]!=' ': continue
        for pa in r.get_atoms():
            for la in atoms:
                if np.linalg.norm(pa.get_coord()-la.get_coord())<=4.0:
                    out.add(r.get_id()[1]); break
    return out
c6=contact_res(cvq, ch6)
print('6F7B CVQ contact residues (auth):', sorted(c6))

for pdb,lig in [('9RJ4','A1JG7'),('9RJ2','A1JG6')]:
    st=mp.get_structure(pdb, f'{S}{pdb}.cif'); m=st[0]
    ch=list(m.get_chains())[0]
    res=[r for r in ch.get_residues() if r.get_id()[0]==' ']
    lat=[a for a in m.get_atoms() if a.get_parent().get_resname()==lig and a.element!='H']
    cidx=sorted({i for i,r in enumerate(res) for la in lat for pa in r.get_atoms()
                 if np.linalg.norm(pa.get_coord()-la.get_coord())<=4.0})
    # map new-structure residue index -> 6F7B auth number by aligned residue order (constructs start 725/726 vs 726)
    mapped={auth6[i] for i in cidx if i < len(auth6)}
    overlap=c6 & mapped
    print(f'\n{pdb} {lig}: {len(cidx)} contact residues; mapped overlap with CVQ pocket: {len(overlap)}/{len(c6)}')
    print('  shared:', sorted(overlap))
    print('  CVQ-only:', sorted(c6-mapped))
    # null: 1000 random residue sets of same size from kinase domain
    rng=np.random.default_rng(1)
    domain=set(auth6)
    null=[len(c6 & set(rng.choice(list(domain), size=len(cidx), replace=False))) for _ in range(1000)]
    z=(len(overlap)-np.mean(null))/np.std(null)
    print(f'  random-set mean overlap={np.mean(null):.2f}, z={z:.1f}, empirical p={(np.array(null)>=len(overlap)).mean():.3f}')
