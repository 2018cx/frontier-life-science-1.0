from Bio.PDB import MMCIFParser
import numpy as np
for pid in ['6O2P','8EIQ']:
 s=MMCIFParser(QUIET=True).get_structure(pid,f'/app/analysis/{pid}.cif')[0]
 lig=[r for c in s for r in c if r.resname=='VX7'][0]
 f=[r for c in s for r in c if r.id[0]==' ' and r.id[1]==312 and c.id=='A'][0]
 for name,r in [('VX7',lig),('PHE312',f)]:
  occ=np.array([a.occupancy for a in r.get_atoms()]); b=np.array([a.bfactor for a in r.get_atoms()])
  print(pid,name,'n_atoms',len(r),'occupancy min/max',occ.min(),occ.max(),'B mean/min/max',b.mean(),b.min(),b.max())
