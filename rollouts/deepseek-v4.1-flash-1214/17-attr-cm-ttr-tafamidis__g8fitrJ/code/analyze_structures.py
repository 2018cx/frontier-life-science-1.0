import json,re
from pathlib import Path
import numpy as np,pandas as pd
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from scipy.spatial.distance import cdist
ROOT=Path('/app/analysis/structures')
AA={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def kabsch(P,Q):
 # map P onto Q
 pc=P-P.mean(0);qc=Q-Q.mean(0);u,s,vt=np.linalg.svd(pc.T@qc);R=u@vt
 if np.linalg.det(R)<0:vt[-1]*=-1;R=u@vt
 return R,Q.mean(0)-P.mean(0)@R

def transform(P,R,t):return P@R+t

def ops_for(id):
 d=MMCIF2Dict(str(ROOT/f'{id}.cif'));ids=d['_pdbx_struct_oper_list.id'];out=[]
 for j in range(len(ids)):
  R=np.array([[float(d[f'_pdbx_struct_oper_list.matrix[{i}][{k}]'][j]) for k in range(1,4)] for i in range(1,4)])
  t=np.array([float(d[f'_pdbx_struct_oper_list.vector[{i}]'][j]) for i in range(1,4)])
  out.append((R,t))
 return out

def structure(id):return MMCIFParser(QUIET=True).get_structure(id,str(ROOT/f'{id}.cif'))[0]

def assembly(id):
 model=structure(id);ops=ops_for(id);chains=[];ligs=[]
 for oi,(R,t) in enumerate(ops,1):
  for c in model:
   aa=[];ca={}
   for res in c:
    if res.id[0]==' ' and res.resname in AA:
     for a in res:
      if a.element!='H':aa.append((*transform(a.coord[None,:],R,t)[0],c.id,res.id[1],res.resname,a.name,a.bfactor,a.occupancy))
     if 'CA' in res:ca[res.id[1]]=transform(res['CA'].coord[None,:],R,t)[0]
   if ca:chains.append({'name':f'{c.id}{oi}','base':c.id,'op':oi,'ca':ca,'atoms':pd.DataFrame(aa,columns=['x','y','z','chain','resi','resname','atom','bfactor','occ'])})
   for res in c:
    if res.id[0].startswith('H_3MI'):
     ats=[];atoms0=[]
     for a in res:
      if a.element!='H':
       ats.append(transform(a.coord[None,:],R,t)[0]);atoms0.append({'atom':a.name,'x':a.coord[0],'y':a.coord[1],'z':a.coord[2],'element':a.element,'bfactor':a.bfactor,'occ':a.occupancy})
     ligs.append({'name':f'{c.id}3MI{oi}','op':oi,'xyz':np.array(ats),'atoms':atoms0})
 return chains,ligs

def rmsdfit(P,Q):
 R,t=kabsch(P,Q);Qp=transform(P,R,t);return float(np.sqrt(np.mean(np.sum((Qp-Q)**2,axis=1)))),R,t

def ca_common(c1,c2):
 ids=sorted(set(c1['ca'])&set(c2['ca']));P=np.array([c1['ca'][i] for i in ids]);Q=np.array([c2['ca'][i] for i in ids]);return ids,P,Q

# Drug identity from authoritative raw structure records and PubChem SDF.
def molkey(path):
 x=Chem.MolFromMolFile(str(path),removeHs=False,sanitize=True)
 return Chem.MolToInchiKey(x),rdMolDescriptors.CalcMolFormula(x),x.GetNumAtoms()
pdb_path=ROOT/'3MI_ideal.sdf'
print('identity RCSB3MI',molkey(pdb_path))
print('identity PubChem',molkey(Path('/app/analysis/tafamidis_pubchem_3d.sdf')))

# Binding geometry in assembled crystal structures.
for id in ['3TCT','4HIS']:
 chains,ligs=assembly(id);rows=[];contacts=[]
 for lig in ligs:
  for ch in chains:
   A=ch['atoms'];D=cdist(lig['xyz'],A[['x','y','z']].values);idx=np.argwhere(D<=4.0)
   if len(idx):
    res=sorted(set((int(A.iloc[y].resi),A.iloc[y].resname) for x,y in idx))
    rows.append({'ligand':lig['name'],'protein_chain':ch['name'],'op':ch['op'],'heavy_atom_pairs':len(idx),'min_distance':float(D.min()),'residues':','.join(f'{resn}{r}' for r,resn in res)})
    contacts.append((lig['name'],ch['name'],D.min(),res))
 print('\nCONTACTS',id)
 print(pd.DataFrame(rows).to_string(index=False))
 # ligand copies and contacted chain count/interface labels
 for lig in ligs:
  touched=[]
  for ch in chains:
   D=cdist(lig['xyz'],ch['atoms'][['x','y','z']].values)
   if D.min()<=4:touched.append(ch)
  print('LIGAND',lig['name'],'ops',[c['op'] for c in touched],'chains',[c['name'] for c in touched], 'avg_occ',np.mean([a['occ'] for a in lig['atoms']]),'avg_B',np.mean([a['bfactor'] for a in lig['atoms']]), 'max_occ',max(a['occ'] for a in lig['atoms']))
 # Polar heavy-atom proximity (descriptive; no hydrogen positions are used).
 polar=[]
 for lig in ligs:
  li=[(a['atom'],np.array([a['x'],a['y'],a['z']])) for a in lig['atoms'] if a['element'] in {'N','O'}]
  for ch in chains:
   pa=ch['atoms'][ch['atoms'].atom.isin(['N','O','S'])]
   for an,xyz in li:
    D=cdist(xyz[None,:],pa[['x','y','z']].values)[0]
    for y in np.where(D<=3.6)[0]:
     polar.append((lig['name'],an,ch['name'],pa.iloc[y].resname+str(int(pa.iloc[y].resi))+':'+pa.iloc[y].atom,float(D[y])))
 print('POLAR<=3.6A',sorted(set(polar),key=lambda x:(x[0],x[-1]))[:30])

# Compare WT and amyloidogenic V122I tafamidis poses after whole-assembly CA alignment.
c1,l1=assembly('3TCT');c2,l2=assembly('4HIS')
# Match labels A1,B1,A2,B2 based on base/op.
p=[];q=[]
for a in c1:
 for b in c2:
  if a['name']==b['name']:
   ids=sorted(set(a['ca'])&set(b['ca']));p.extend(a['ca'][i] for i in ids);q.extend(b['ca'][i] for i in ids)
R,t=kabsch(np.array(p),np.array(q))
print('\nWT-to-V122I tetramer CA RMSD',np.sqrt(np.mean(np.sum((transform(np.array(p),R,t)-np.array(q))**2,axis=1))),'n',len(p))
def pose_rmsd(a,b):
 da={x['atom']:np.array([x['x'],x['y'],x['z']]) for x in a['atoms']};db={x['atom']:np.array([x['x'],x['y'],x['z']]) for x in b['atoms']}
 common=sorted(set(da)&set(db));return np.sqrt(np.mean(np.sum((transform(np.array([da[k] for k in common]),R,t)-np.array([db[k] for k in common]))**2,axis=1))),len(common)
for a in l1:
 vals=[pose_rmsd(a,b) for b in l2]
 print('pose WT',a['name'],'best to V122I',min(vals,key=lambda z:z[0]))

# Fibril structures: residue coverage, inter-rung backbone H bonds, conformational RMSD from native.
def hbonds(chains,cut=3.6):
 rows=[]
 for i,a in enumerate(chains):
  A=a['atoms'];Aa=A[A.atom.str.match(r'^(N|O)$')].copy();Aa['one']=Aa.resname.map(AA)
  for j,b in enumerate(chains):
   if j<=i:continue
   B=b['atoms'];Bb=B[B.atom.str.match(r'^(N|O)$')].copy();Bb['one']=Bb.resname.map(AA)
   # Backbone-ish N/O pairs; exclude same atom types and implausible sequence-separation not applicable across rungs.
   D=cdist(Aa[['x','y','z']].values,Bb[['x','y','z']].values);mask=(D<cut)&(Aa.atom.values[:,None]!=Bb.atom.values[None,:])
   n=0;pairs=[]
   # avoid multiple H bonds to same donor/acceptor via closest
   for x,y in np.argwhere(mask):
    if Aa.iloc[x].atom=='N' and Bb.iloc[y].atom=='O' or Aa.iloc[x].atom=='O' and Bb.iloc[y].atom=='N':
     n+=1;pairs.append((int(Aa.iloc[x].resi),int(Bb.iloc[y].resi),float(D[x,y])))
   if n:rows.append({'pair':f'{a['name']}-{b['name']}','n_N_O_contacts':n,'distinct_residue_pairs':len(set((x,y) for x,y,d in pairs)),'median_distance':np.median([d for x,y,d in pairs])})
 return pd.DataFrame(rows)

native=assembly('1F41')[0]
for id in ['8E7D','8E7H','8ADE','6SDZ','9NNN','8TDN']:
 chains=assembly(id)[0];hb=hbonds(chains)
 # select two rungs with maximum contacts
 top=hb.sort_values('n_N_O_contacts',ascending=False).head(3) if len(hb) else hb
 # common CA RMSD native chain A/B to each fibril chain; take lowest
 vals=[]
 for ch in chains:
  for nc in native[:2]:
   ids=np.array(sorted(set(ch['ca'])&set(nc['ca'])))
   P=np.array([nc['ca'][i] for i in ids]);Q=np.array([ch['ca'][i] for i in ids])
   vals.append((rmsdfit(P,Q)[0],ch['name'],nc['name'],len(ids)))
 best=min(vals)
 print('\nFIBRIL',id,'chains',len(chains),'covered residues per chain',min(len(c['ca']) for c in chains),max(len(c['ca']) for c in chains))
 print('best native-to-fibril CA RMSD',best)
 print(top.to_string(index=False))

# WT vs variant fibril fold RMSD: each WT chain against each variant chain.
wt=assembly('8E7D')[0]
for id in ['6SDZ','9NNN','8TDN']:
 var=assembly(id)[0];vals=[]
 for a in wt:
  for b in var:
   ids=np.array(sorted(set(a['ca'])&set(b['ca'])));P=np.array([a['ca'][i] for i in ids]);Q=np.array([b['ca'][i] for i in ids]);vals.append((rmsdfit(P,Q)[0],len(ids),a['name'],b['name']))
 print('WT 8E7D to',id,'best CA RMSD',min(vals))

# Independent wild-type cardiac fibril deposits and confirmed variants.
fid=['8E7D','8E7H','8ADE','8TDN','6SDZ']
F={id:assembly(id)[0] for id in fid}
for i,a_id in enumerate(fid):
 for b_id in fid[i+1:]:
  vals=[]
  for a in F[a_id]:
   for b in F[b_id]:
    ids=np.array(sorted(set(a['ca'])&set(b['ca'])));P=np.array([a['ca'][x] for x in ids]);Q=np.array([b['ca'][x] for x in ids]);vals.append((rmsdfit(P,Q)[0],len(ids),a['name'],b['name']))
  print('FOLD BEST',a_id,b_id,min(vals))
