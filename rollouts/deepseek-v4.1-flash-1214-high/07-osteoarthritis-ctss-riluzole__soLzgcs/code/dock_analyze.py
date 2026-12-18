from Bio.PDB import PDBParser
from rdkit import Chem
import numpy as np, glob, re, os
from pathlib import Path
O=Path('/app/analysis/docking'); S=Path('/app/data/structures')
# parse first model from pdbqt
def parse_pdbqt(path):
 out=[]
 for l in open(path):
  if l.startswith(('ATOM','HETATM')):
   typ=l[77:79].strip(); el=typ[0] if typ else l[76:78].strip()
   if typ.startswith('H'): continue
   try: out.append([el,l[30:54],float(l[30:38]),float(l[38:46]),float(l[46:54])])
   except: pass
  elif l.startswith('ENDMDL'): break
 return out
def first_score(log):
 for l in open(log):
  p=l.split()
  if p and p[0]=='1':
   try: return float(p[1])
   except: pass
# reference pocket residues within 4.5 A of 1NQC C4P
st=PDBParser(QUIET=True).get_structure('1nqc',S/'1NQC.pdb'); ligpts=[]
for a in st.get_atoms():
 if a.get_parent().get_resname() in ['C4P','BLN','O64','2FZ']: pass
# find C4P atoms
for a in st.get_atoms():
 if a.get_parent().get_resname()=='C4P': ligpts.append(a.coord)
ligpts=np.array(ligpts)
contacts={}
for res in next(iter(next(st.get_models()).get_chains())).get_residues():
 if res.id[0]!=' ': continue
 pts=np.array([a.coord for a in res.get_atoms() if a.element!='H'])
 if len(pts):
  d=np.sqrt(((pts[:,None,:]-ligpts[None,:,:])**2).sum(2)).min()
  if d<4.5: contacts[res.id[1]]=(res.get_resname(),float(d))
print('1NQC C4P pocket residues <=4.5A:',contacts)
# analyze poses contact to catalytic C25 and pocket
catpts=None
for res in next(iter(next(st.get_models()).get_chains())).get_residues():
 if res.id[1]==25:
  catpts={a.name:a.coord for a in res.get_atoms()}
for name in ['riluzole_neutral','riluzole_plus','C4P']+[os.path.basename(x)[:-9] for x in glob.glob(str(O/'decoy_*.vina.log'))]:
 log=O/(name+'.vina.log'); pose=O/(name+'_out.pdbqt')
 if not log.exists() or not pose.exists(): print(name,'missing');continue
 atoms=parse_pdbqt(pose); coords=np.array([a[2:] for a in atoms]); score=first_score(log)
 # contacts to residues, min heavy atom dist each residue, count <4.0
 cc=[]
 for res in next(iter(next(st.get_models()).get_chains())).get_residues():
  if res.id[0]!=' ': continue
  pts=np.array([a.coord for a in res.get_atoms() if a.element!='H'])
  if len(pts):
   d=np.sqrt(((pts[:,None,:]-coords[None,:,:])**2).sum(2)).min()
   if d<4.0: cc.append((res.id[1],res.get_resname(),round(float(d),2)))
 # ligand centroid distance from C4P center
 cent=np.array([-.24109375,10.823063,50.38403]); cd=float(np.linalg.norm(coords.mean(0)-cent))
 # min dist to Cys25 SG
 sg=catpts.get('SG'); dcat=float(np.sqrt(((coords-sg)**2).sum(1)).min()) if sg is not None else None
 # clashes <2.0 A receptor heavy
 allp=np.array([a.coord for r in next(iter(next(st.get_models()).get_chains())).get_residues() if r.id[0]==' ' for a in r.get_atoms() if a.element!='H'])
 # mindist each ligand atom to protein (subsample okay)
 clashes=0
 for p in coords:
  if np.sqrt(((allp-p)**2).sum(1)).min()<2.0: clashes+=1
 print(name,'score',score,'centroid_dist',round(cd,2),'d_Cys25_SG',round(dcat,2) if dcat else None,'clashes',clashes,'contacts',cc)
