from Bio.PDB import MMCIFParser
import numpy as np, json
p='/app/analysis/data/6O2P.cif'
s=MMCIFParser(QUIET=True).get_structure('6O2P',p)
m=next(s.get_models()); ch=m['A']
# all hetero residue IDs/names
h=[(r.id,r.resname) for r in ch if r.id[0] != ' ']
print('hetero',h)
lig=None
for r in ch:
    if r.resname.strip()=='VX7': lig=r
print('ligand',lig.id if lig else None, 'atoms',len(list(lig.get_atoms())) if lig else None)
if lig:
    la=np.array([a.coord for a in lig.get_atoms()])
    ds=[]
    for r in ch:
        if r.id[0]==' ':
            ra=np.array([a.coord for a in r.get_atoms() if a.element!='H'])
            if len(ra):
                d=np.min(np.linalg.norm(ra[:,None,:]-la[None,:,:],axis=2))
                ds.append((d,r.resname,r.id[1]))
    for x in sorted(ds)[:20]: print('near',x)
    for r in ch:
        if r.id[0]==' ' and r.id[1]==312:
            ra=np.array([a.coord for a in r.get_atoms()])
            print('312 identity',r.resname,'mindist',np.min(np.linalg.norm(ra[:,None,:]-la[None,:,:],axis=2)))
