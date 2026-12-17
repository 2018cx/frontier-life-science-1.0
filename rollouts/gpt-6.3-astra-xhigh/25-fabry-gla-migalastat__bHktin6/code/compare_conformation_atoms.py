from pathlib import Path
import json,numpy as np
import gemmi
from Bio.PDB import MMCIFParser
root=Path('/app/analysis/raw');out=Path('/app/analysis/results')
parser=MMCIFParser(QUIET=True)
S={x:parser.get_structure(x,str(root/f'{x}.cif')) for x in ['3S5Y','3GXN','3HG2']}
bound=S['3S5Y'][0]['A']; lig=next(r for r in bound if r.resname=='DGJ')
# contacts based on bound heavy atoms
from scipy.spatial.distance import cdist
la=[a for a in lig if a.element not in ('H','D')]; lx=np.array([a.coord for a in la]); contacts=[]
for r in bound:
 if r.id[0]!=' ':continue
 ats=[a for a in r if a.element not in ('H','D')]
 if not ats:continue
 d=float(cdist(np.array([a.coord for a in ats]),lx).min())
 if d<=5:contacts.append((r.id[1],r.resname,d))
# Align reference chain onto bound using CA atoms, then residuewise mainchain and sidechain heavy-atom RMSD by matching names.
results=[]
for name in ['3GXN','3HG2']:
 ref=S[name][0]['A']; pos=[];X=[];Y=[]
 for r in bound:
  if r.id[0]==' ' and r.id[1] in ref and 'CA' in r and 'CA' in ref[r.id[1]]:
   pos.append(r.id[1]);Y.append(r['CA'].coord);X.append(ref[r.id[1]]['CA'].coord)
 X=np.array(X);Y=np.array(Y);xc=X.mean(0);yc=Y.mean(0);A=X-xc;B=Y-yc
 u,s,v=np.linalg.svd(A.T@B);sign=np.sign(np.linalg.det(u@v));R=u@np.diag([1,1,sign])@v;t=yc-xc@R
 item={'reference':name,'residues':[]}
 for p,refname,d in contacts:
  b=bound[p];q=ref[p]
  def rms(atom_names):
   pairs=[(b[k].coord,q[k].coord) for k in atom_names if k in b and k in q]
   if not pairs:return None,len([])
   bc=np.array([x[0] for x in pairs]);rc=np.array([x[1] for x in pairs])@R+t
   return float(np.sqrt(np.mean(np.sum((bc-rc)**2,axis=1)))),len(pairs)
  names=[a.name for a in b if a.element not in ('H','D')]
  bb=[k for k in names if k in ['N','CA','C','O','OXT']]
  sc=[k for k in names if k not in ['N','CA','C','O','OXT']]
  main,nmain=rms(bb);side,nside=rms(sc)
  item['residues'].append({'position':p,'resname':refname,'ligand_min_distance_A':d,'mainchain_RMSD_A':main,'sidechain_RMSD_A':side,'matched_sidechain_heavy_atoms':nside,'CA_shift_A':float(np.linalg.norm(np.array(b['CA'].coord)-(np.array(q['CA'].coord)@R+t)))})
 results.append(item)
(out/'contact_residue_conformation.json').write_text(json.dumps(results,indent=2))
for x in results:
 print('\nvs',x['reference'])
 for r in x['residues']:print(r)
