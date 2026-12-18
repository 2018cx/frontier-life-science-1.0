#!/usr/bin/env python3
from pathlib import Path
from collections import Counter
import json, math
import numpy as np
import pandas as pd
import gemmi
from Bio.SeqUtils import seq1
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT=Path('/app');TABLES=ROOT/'analysis/tables';TABLES.mkdir(exist_ok=True,parents=True)
AA={aa.upper():aa for aa in ['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL']}
def load(pid):
 s=gemmi.read_structure(str(ROOT/f'data/raw/rcsb/{pid}.cif.gz'));s.setup_entities();return s
def chain(st,ch):return st[0][ch]
def resmap(st,ch,exclude_core_missing=False):
 return {r.seqid.num:r for r in chain(st,ch) if r.name in AA}
def say(r):return f'{seq1(r.name)}{r.seqid.num}'
def xyz(atom):return np.array([atom.pos.x,atom.pos.y,atom.pos.z],dtype=float)
def atoms(res,heavy=True):return [a for a in res if not heavy or a.element.name!='H']
def centroid(res):return np.array([xyz(a) for a in atoms(res)]).mean(axis=0)

identity=[]
for name,path in [('PubChem CID59634741',ROOT/'data/raw/pubchem/mitapivat_sdf.sdf'),('RCSB component WV2',ROOT/'data/raw/rcsb/WV2_component.sdf')]:
 m=Chem.SDMolSupplier(str(path),removeHs=False,sanitize=True)[0]
 identity.append({'record':name,'formula':rdMolDescriptors.CalcMolFormula(m),'InChIKey':Chem.MolToInchiKey(m),'heavy_atoms':m.GetNumHeavyAtoms(),'hydrogens':sum(a.GetAtomicNum()==1 for a in m.GetAtoms()),'SMILES':Chem.MolToSmiles(Chem.RemoveHs(m))})
print('CHEMICAL IDENTITY',identity)
assert len({r['InChIKey'] for r in identity})==1
pd.DataFrame(identity).to_csv(TABLES/'chemical_identity.csv',index=False)

ref=json.loads((ROOT/'data/raw/ensembl/PKLR_canonical_protein.json').read_text())['seq']
for pid in ['9VXP','9WDO','9WEZ']:
 entity=json.loads((ROOT/f'data/raw/rcsb/entity_{pid}_1.json').read_text())
 a=entity['rcsb_polymer_entity_align'][0]['aligned_regions'][0]
 st=load(pid);observed=[(r.seqid.num,seq1(r.name)) for r in chain(st,'A') if r.name in AA]
 test=all(ref[position-1]==letter for position,letter in observed)
 print('PROTEIN MAPPING',pid,a,'observed residues',len(observed),'exact P30613/Ensembl identity',test)
 assert test
 if pid=='9VXP':assert a['ref_beg_seq_id']==68 and a['length']==507 and len(observed)==507
 else:assert a['ref_beg_seq_id']==1 and a['length']==574

# P30613-numbered drug contacts in the dual-bound C2 symmetric full-length PKR model.
bound=load('9WDO');contacts=[];drugcopies=[]
for lc in bound[0]:
 for lig in lc:
  if lig.name!='WV2':continue
  drugcopies.append((lc.name,lig.seqid.num,len(atoms(lig))))
  lxyz=np.array([xyz(a) for a in atoms(lig)])
  for pc in bound[0]:
   for pr in pc:
    if pr.name not in AA:continue
    for atom in atoms(pr):
     d=np.linalg.norm(lxyz-xyz(atom),axis=1).min()
     if d<=4.5:
      contacts.append({'ligand_chain':lc.name,'ligand_number':lig.seqid.num,'protein_chain':pc.name,'P30613_position':pr.seqid.num,'residue':pr.name,'protein_atom':atom.name,'minimum_distance_A':float(d)})
contacts=pd.DataFrame(contacts)
contacts.to_csv(TABLES/'9WDO_ligand_contacts.csv',index=False)
print('DRUG COPIES',drugcopies,'contact protein-chain/atom rows',len(contacts),'minimum',contacts.minimum_distance_A.min())
summary=[]
for key,df in contacts.groupby(['ligand_chain','ligand_number']):
 subunits=sorted(set(df.protein_chain));positions=sorted(set(df.P30613_position))
 summary.append({'ligand':f'{key[0]}:{key[1]}','subunits':','.join(subunits),'n_subunits':len(subunits),'n_contact_residues':len(positions),'residue_positions':','.join(map(str,positions)),'minimum_distance_A':df.minimum_distance_A.min()})
 print('CONTACT SUMMARY',summary[-1])
pd.DataFrame(summary).to_csv(TABLES/'9WDO_ligand_contact_summary.csv',index=False)

# Overlay whole A/C pairs on shared C-alpha positions, excluding the pocket itself.
# Kabsch maps bound coordinates into each control's fixed reference frame.
def kabsch_pairs(mobile,bound_points):
 mc=[];bc=[]
 for ch in ['A','C']:
  a=resmap(mobile,ch);b=resmap(bound,ch)
  for pos in sorted(set(a)&set(b)):
   if CORE_POSITIONS and pos in CORE_POSITIONS:continue
   ac=a[pos].find_atom('CA','*');bc_at=b[pos].find_atom('CA','*')
   if ac and bc_at and a[pos].name==b[pos].name:
    mc.append(xyz(ac));bc.append(xyz(bc_at))
 mc=np.array(mc);bc=np.array(bc)
 mc0=mc.mean(axis=0);bc0=bc.mean(axis=0)
 U,S,Vt=np.linalg.svd((bc-bc0).T@(mc-mc0))
 R=U@Vt
 if np.linalg.det(R)<0:
  U[:,-1]*=-1;R=U@Vt
 mapped=(bc-bc0)@R+mc0
 return len(mc),float(np.sqrt(np.mean(np.sum((mapped-mc)**2,axis=1)))),R,mc0-bc0@R

def transform(point,R,t):return np.asarray(point)@R+t
CORE_POSITIONS={69,70,73,354,357,358,396,397,431,432,433,436,437,440}
ligand=chain(bound,'A').find_residue(gemi.SeqId(601,' ')) if False else next(r for r in chain(bound,'A') if r.name=='WV2')
lig_native=np.array([xyz(a) for a in atoms(ligand)])
all_results=[]
for pid in ['9VXP','9WEZ']:
 mob=load(pid);n,rms,R,t=kabsch_pairs(mob,bound)
 lig=lig_native@R+t
 print('ALIGN',pid,'nCA excluding all pockets',n,'RMSD',rms)
 centroid=lig.mean(axis=0)
 closest=1e9;closest_atom=None;heavy_dist=[]
 for ch in ['A','C']:
  for pr in resmap(mob,ch).values():
   for a in atoms(pr):
    d=np.linalg.norm(lig-xyz(a),axis=1).min();heavy_dist.append(d)
    if d<closest:closest=d;closest_atom=(ch,say(pr),a.name)
 heavy_dist=np.array(heavy_dist)
 print('STERIC',pid,'min drug-heavy-atom distance',closest,closest_atom,'counts',{str(cut):int((heavy_dist<cut).sum()) for cut in [1.5,2,2.5,3,3.5,4]})
 # Pocket motion and controls with distance to last atom centroid.
 changes=[]
 for ch in ['A','C']:
  m=resmap(mob,ch);b=resmap(bound,ch)
  for position in sorted(set(m)&set(b)&CORE_POSITIONS):
   for atom_name in ['CA','CB']:
    a=m[position].find_atom(atom_name,'*');ba=b[position].find_atom(atom_name,'*')
    if a and ba:
     p0=xyz(a);p1=xyz(ba)@R+t
     change=np.linalg.norm(p1-p0)
     changes.append({'control':pid,'chain':ch,'position':position,'residue':m[position].name,'atom':atom_name,'displacement_A':change})
     all_results.append({'control':pid,'atom':f'{ch}:{say(m[position])}:{atom_name}','displacement_A':change,'control_to_bound_drug_centroid_A':np.linalg.norm(p0-centroid),'bound_ligand_atom_min_to_control_atom_A':np.linalg.norm(lig-p0,axis=1).min()})
 df=pd.DataFrame(changes)
 print('POCKET_CHANGES',pid,df.to_string(index=False))
 df.to_csv(TABLES/f'{pid}_vs_9WDO_pocket_displacements.csv',index=False)
 pd.DataFrame([{'control':pid,'aligned_CA':n,'RMSD_A':rms,'minimum_drug_atom_to_control_atom_A':closest,**{f'n_pairs_below_{cut}A':int((heavy_dist<cut).sum()) for cut in [1.5,2,2.5,3,3.5,4]}}]).to_csv(TABLES/f'{pid}_control_stats.csv',index=False)

# This independently checked crystal is the 543-aa PK-L splice isoform, not full-length PK-R.
# Inter-ligand geometry therefore must not be presented as another PK-R confirmation.
st=load('8XFD');comps=[(c.name,r.name,r.seqid.num) for c in st[0] for r in c if r.name in ['WV2','FBP']]
print('8XFD_DEPOSITED_COMPONENTS',comps)
drug=[(c.name,r) for c in st[0] for r in c if r.name=='WV2'];fbp=[r for c in st[0] for r in c if r.name=='FBP']
distance_pairs=[]
for i in range(len(drug)):
 for j in range(len(fbp)):
  dc=np.array([xyz(a) for a in atoms(drug[i][1])]);fc=np.array([xyz(a) for a in atoms(fbp[j])]);d=float(np.linalg.norm(dc[:,None,:]-fc[None,:,:],axis=2).min())
  distance_pairs.append({'drug_chain':drug[i][0],'drug_num':drug[i][1].seqid.num,'FBP_num':fbp[j].seqid.num,'minimum_atom_distance_A':d})
pdf=pd.DataFrame(distance_pairs);pdf.to_csv(TABLES/'8XFD_drug_FBP_distances.csv',index=False)
print('8XFD minimum drug-FBP distance',pdf.minimum_atom_distance_A.min())
# Variant selections supplied separately; no phenotype inference from structural proximity alone.
selection=ROOT/'analysis/tables/variant_structure_selection.json'
if selection.exists():
 selections=json.loads(selection.read_text());apo=load('9VXP');amap=resmap(apo,'A');bmap=resmap(bound,'A')
 rows=[]
 for sel in selections:
  p=sel['position'];ar=amap.get(p);br=bmap.get(p)
  assert ar is not None and br is not None
  al=resmap(apo,'C');bl=resmap(bound,'C')
  near=[]
  for ch in ['A','C']:
   for r in resmap(apo,ch).values():
    d=float(np.linalg.norm(np.array([xyz(a) for a in atoms(r)])-centroid(ar),axis=1).min()) if False else float(np.linalg.norm(np.array([xyz(a) for a in atoms(r)])[:,None,:]-np.array([xyz(a) for a in atoms(ar)])[None,:,:],axis=2).min())
    if d<=5.0:near.append({'chain':ch,'residue':say(r),'min_distance_A':d})
  nativelig=np.array([xyz(a) for a in atoms(ligand)])
  arxxx=np.array([xyz(a) for a in atoms(ar)])
  dmin=float(np.linalg.norm(nativelig[:,None,:]-arxxx[None,:,:],axis=2).min())
  rows.append({'classification':sel['classification'],'P30613_position':p,'apo_identity':ar.name,'bound_identity':br.name,'apo_nearest_neighbours':json.dumps(near),'drug_min_atom_distance_A_without_overlays':dmin})
 print('VARIANT LOCAL ENVIRONMENTS',rows)
 pd.DataFrame(rows).to_csv(TABLES/'variant_structural_context.csv',index=False)
