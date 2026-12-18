import numpy as np, json, math
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
P=MMCIFParser(QUIET=True)
files={'8HEZ':'/app/analysis/data/8HEZ.cif','7YNK':'/app/analysis/data/7YNK.cif','7YNJ':'/app/analysis/data/7YNJ.cif'}

def prot(st,chain='A'):
    return [r for r in st[chain] if r.id[0]==' ' and 'CA' in r]
def kabsch(P,Q):
    # P,Q nx3; align P to Q
    pc=P.mean(0); qc=Q.mean(0); H=(P-pc).T@(Q-qc); U,S,Vt=np.linalg.svd(H); d=np.linalg.det(Vt.T@U.T); R=Vt.T@np.diag([1,1,d])@U.T
    return np.sqrt((((P-pc)@R.T+qc-Q)**2).sum(1).mean()),R,qc-pc@R.T

s={k:P.get_structure(k,f)[0] for k,f in files.items()}
for k in files:
    st=s[k]; print(k,'chains',[(c.id,len(list(c.get_residues()))) for c in st])
# direct contacts 8HEZ ligand LE6 to chain A residues
st=s['8HEZ']; lig=[r for r in st.get_residues() if r.resname=='LE6']
print('LE6 residues',[(r.parent.id,r.id) for r in lig])
lig=lig[0]; la=[a for a in lig.get_atoms() if a.element!='H']
contacts=[]
for chain in st:
  for r in chain:
    if r.id[0]!=' ': continue
    near=[]
    for a in r.get_atoms():
      if a.element=='H':continue
      for l in la:
        dist=a-l
        if dist<=4.5:near.append((dist,a.name,l.name))
    if near:
      near.sort(); contacts.append({'chain':chain.id,'resname':r.resname,'seqid':r.id[1],'min_dist':float(near[0][0]), 'protein_atom':near[0][1], 'ligand_atom':near[0][2], 'n_pairs':len(near)})
contacts.sort(key=lambda x:x['min_dist'])
open('/app/analysis/out/8HEZ_dapagliflozin_contacts_4p5A.json','w').write(json.dumps(contacts,indent=2))
print('contacts <=4.5',len(contacts))
for x in contacts[:30]: print(x)
# compare SGLT2 CA coordinate sets by residue IDs, chain A and map alternate offsets
refres={r.id[1]:r['CA'] for r in prot(s['8HEZ'])}
for refid in ['7YNK','7YNJ']:
  qr={r.id[1]:r['CA'] for r in prot(s[refid])}
  common=sorted(set(refres)&set(qr)); print(refid,'common',len(common),common[:3],common[-3:])
  if len(common)>0:
    P1=np.array([refres[i].coord for i in common]); Q1=np.array([qr[i].coord for i in common]); rms,R,t=kabsch(P1,Q1); print('rmsd all CA',float(rms))
    # sum of gate distances between intracellular-facing pair from labels based on closest contact? report domain split N/C median resid delta distribution
    dif=np.sqrt(((P1@R.T+t-Q1)**2).sum(1))
    print('dist quantiles',[float(x) for x in np.quantile(dif,[0,.1,.25,.5,.75,.9,1])])
# direct bounds and pocket residues split helical/other
