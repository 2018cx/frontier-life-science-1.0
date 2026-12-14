from Bio.PDB import MMCIFParser
import warnings; warnings.filterwarnings('ignore')
p=MMCIFParser(QUIET=True)
s=p.get_structure('9MGL','/app/data/pdb/9MGL.cif')
model=next(s.get_models())
for ch in model:
    res=list(ch.get_residues())
    het=[r for r in res if r.id[0].startswith('H_') or r.id[0] not in (' ','W')]
    prot=[r for r in res if r.id[0]==' ']
    names=set(r.get_resname() for r in het)
    first=prot[0].id[1] if prot else None; last=prot[-1].id[1] if prot else None
    print('chain',ch.id,'n_prot_res',len(prot),'range',first,last,'het',names)
# find ligand residues details
for ch in model:
    for r in ch.get_residues():
        if r.get_resname() in ('A1BLM','MTA'):
            atoms=list(r.get_atoms())
            import numpy as np
            occ=set(round(a.get_occupancy(),2) for a in atoms)
            bf=[a.get_bfactor() for a in atoms]
            print(r.get_resname(),'chain',ch.id,'resseq',r.id[1],'n_atoms',len(atoms),'occupancy',occ,'B mean/min/max',round(np.mean(bf),1),round(min(bf),1),round(max(bf),1))
