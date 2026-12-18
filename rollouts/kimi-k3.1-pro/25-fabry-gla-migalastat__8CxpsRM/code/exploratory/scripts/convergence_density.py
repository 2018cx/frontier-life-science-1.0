from pathlib import Path
import gemmi,numpy as np,pandas as pd
RAW=Path('/app/data/raw');DER=Path('/app/data/derived')
def load(p):
 s=gemmi.read_structure(str(RAW/f'{p}.cif'));s.setup_entities();return s[0]
def getl(p,chain='A'):
 m=load(p);return [r for r in m[chain] if r.name=='DGJ'][0]
def ca(p):
 m=load(p);d={}
 for r in m['A']:
  if r.entity_type.name=='Polymer':
   a=r.find_atom('CA','*')
   if a:d[int(r.seqid.num)]=np.array([a.pos.x,a.pos.y,a.pos.z])
 return d
for pdb in ['3TV8','3GXN']:
 gap=gemmi.read_ccp4_map(str(RAW/f'{pdb}.ccp4'),setup=True);gmp=gap.grid; arr=np.array(gmp)
 m=load(pdb);out=[]
 for chain in ['A','B']:
  for r in m[chain]:
   if r.name=='DGJ':
    for a in r:
     if a.element.name!='H':out.append({'state':'DGJ','chain':chain,'rho':gmp.interpolate_value(a.pos,1),'residue':r.name+str(r.seqid.num),'atom':a.name})
   if r.name=='SO4':
    for a in r:
     out.append({'state':'sulfate','chain':chain,'rho':gmp.interpolate_value(a.pos,1),'residue':r.name+str(r.seqid.num),'atom':a.name})
 df=pd.DataFrame(out);print('3TV8 density raw density map unit std',np.std(arr),'records',df.groupby(['state','chain']).rho.agg(['count','min','mean','max']).to_string(),flush=True);df.to_csv(DER/'3TV8_atom_density.csv',index=False)
# Sample RMS of side chain ligand contacts after global fit, not less pure component+cell incorrectly ascribed to whole proteins.
def cf(p):
 m=load(p);o={}
 for r in m['A']:
  if r.entity_type.name=='Polymer':
   a=r.find_atom('CA','*')
   if a:o[int(r.seqid.num)]=np.array([a.pos.x,a.pos.y,a.pos.z])
 return o
def allprot(p):
 m=load(p);o={}
 for r in m['A']:
  if r.entity_type.name=='Polymer':
   o[int(r.seqid.num)]={a.name:gemmi.Position(a.pos.x,a.pos.y,a.pos.z) for a in r if a.element.name!='H'}
 return o
sups={}
for q in ['3GXN','3HG2','3TV8']:
 c1=cf('3S5Y');c2=cf(q);sites=sorted(set(c1)&set(c2));s=gemmi.superpose_positions([gemmi.Position(*c1[i]) for i in sites],[gemmi.Position(*c2[i]) for i in sites]);sups[q]=s.transform
 print('transform',q,s.rmsd)
states={p:allprot(p) for p in ['3S5Y','3XT','3GXN','3HG2','3TV8'] if p!='3XT'}
for q in ['3GXN','3HG2','3TV8']:
 out=[]
 for n in [47,92,93,134,142,168,170,203,206,207,227,231]:
  for atom in ['CA','CB','OD1']:
   if atom not in states['3S5Y'][n] or atom not in states[q][n]:continue
   d=(sups[q].apply(states[q][n][atom])-states['3S5Y'][n][atom]).length()
   out.append({'apo_or_other_DGJ':q,'site':n,'atom':atom,'distance':d})
 df=pd.DataFrame(out);print('local residue coordinates',q,df.to_string(index=False),flush=True)
# atom pair distances same concentration curating predicted donor vs acceptor without explicit H from 3tv8
for pdb in ['3S5Y','3TV8','3GXN','3HG2']:
 m=load(pdb);pocket=[]
 for r in m['A']:
  if r.name=='ASP' and r.seqid.num==170:
   for a in r:pocket.append((pdb,'D170',a.name,list([round(a.pos.x,4),round(a.pos.y,4),round(a.pos.z,4)])))
 print('D170coords',pocket)
 # Distances among D170 nearest heavy neighbor and ligand_N5 vs Asp OD2
 ns=[a for r in m['A'] if r.name in ['DGJ','SO4'] for a in r if a.name in ['N5','S']]
 for rr in m['A']:
  if rr.name=='ASP' and rr.seqid.num==170:
   for a in rr:
    if a.name=='OD2':print('170OD2 ligand distances',pdb,ns, [a.pos.dist(x.pos) for x in ns])
# Coordinate superposition true within 3S5y chain asu vector no docking context
