#!/usr/bin/env python3
"""Structural context for chlorphenamine at HRH1.
This is ligand alignment into experimentally solved antagonist-bound pockets, not docking or binding evidence."""
import os,re,warnings
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign,rdShapeHelpers,DataStructs,rdFingerprintGenerator
RAW='/app/analysis/raw'; STRUCT=f'{RAW}/structures'; OUT='/app/analysis/out'
warnings.filterwarnings('ignore')

def pdb_atoms(path,ligand_comp=None):
 atoms=[]
 for line in open(path):
  if not line.startswith(('ATOM  ','HETATM')): continue
  try:
   x=float(line[30:38]); y=float(line[38:46]); z=float(line[46:54])
  except ValueError: continue
  rec=dict(record=line[:6].strip(),atom=line[12:16].strip(),resname=line[17:20].strip(),chain=line[21:22].strip(),
           resseq=line[22:26].strip(),icode=line[26:27].strip(),x=x,y=y,z=z,element=(line[76:78].strip() or re.sub(r'[^A-Za-z]','',line[12:16])[:1]).upper())
  rec['is_ligand']=bool(ligand_comp and rec['record']=='HETATM' and rec['resname']==ligand_comp)
  atoms.append(rec)
 return pd.DataFrame(atoms)

def contacts(atoms,ligcoords,cutoff=4.0,exclude_ligand=True):
 # Protein contacts only: exclude the bound ligand, lipids, ions, and water.
 prot=atoms[atoms.record=='ATOM']
 pc=prot[['x','y','z']].to_numpy(); d=np.sqrt(((pc[:,None,:]-ligcoords[None,:,:])**2).sum(2)); near=d.min(1)
 q=prot[near<=cutoff].copy(); q['min_distance']=near[near<=cutoff]
 q['residue']=q.resname+'_'+q.chain+'_'+q.resseq+q.icode
 return q

def bound_ligand(path,comp,template_path):
 block=''.join(line for line in open(path) if line.startswith('HETATM') and line[17:20].strip()==comp)
 mol=Chem.MolFromPDBBlock(block,sanitize=False,removeHs=False)
 tmpl=Chem.MolFromMolFile(template_path,removeHs=True)
 mol=AllChem.AssignBondOrdersFromTemplate(tmpl,mol)
 mol=Chem.RemoveHs(mol)
 Chem.SanitizeMol(mol)
 return mol

def prepare_probe(path):
 m=Chem.MolFromMolFile(path,removeHs=True)
 m=Chem.AddHs(m)
 params=AllChem.ETKDGv3(); params.randomSeed=20261215; params.pruneRmsThresh=0.25
 cids=AllChem.EmbedMultipleConfs(m,numConfs=100,params=params)
 AllChem.MMFFOptimizeMoleculeConfs(m,numThreads=0,maxIters=500)
 return m,list(cids)

structures={
 '3RZE':('5EH','doxepin'), '8X63':('Y5E','mepyramine'), '8X64':('Y5R','desloratadine'), '8X5Y':('XB7','astemizole'),
 '7DFL':('HSM','histamine'), '8YN2':('HSM','histamine')}
contact_rows=[]; bound={}
for pdb,(comp,name) in structures.items():
 atoms=pdb_atoms(f'{STRUCT}/{pdb}.pdb',comp)
 lig=atoms[atoms.is_ligand]
 c=contacts(atoms,lig[['x','y','z']].to_numpy())
 residues=sorted(c.residue.unique())
 contact_rows.append(dict(pdb=pdb,ligand=name,ligand_atoms=len(lig),contact_residue_count=len(residues),contact_residues=';'.join(residues)))
 bound[pdb]=bound_ligand(f'{STRUCT}/{pdb}.pdb',comp,f'{STRUCT}/{comp}_ideal.sdf')
 print(pdb,name,'ligand atoms',len(lig),'contacts',len(residues),';'.join(residues))
pd.DataFrame(contact_rows).to_csv(f'{OUT}/HRH1_structure_ligand_contacts.tsv',sep='\t',index=False)

# 2D and 3D comparisons of chlorphenamine with experimentally bound ligands.
probe,probe_cids=prepare_probe(f'{RAW}/pubchem/chlorphenamine_3d.sdf')
print('chlorphenamine conformers',len(probe_cids))
fpgen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
probe_noh=Chem.RemoveHs(probe)
rows=[]
for pdb,(comp,name) in structures.items():
 ref=bound[pdb]; refh=Chem.AddHs(ref,addCoords=True)
 fp_p=fpgen.GetFingerprint(probe_noh); fp_r=fpgen.GetFingerprint(ref)
 tani=DataStructs.TanimotoSimilarity(fp_p,fp_r)
 best=None
 for cid in probe_cids:
  p=Chem.Mol(probe,False,cid)
  try:
   o3a=rdMolAlign.GetO3A(p,refh,prbCid=0,refCid=0)
   score=o3a.Score(); o3a.Align()
   p_noh=Chem.RemoveHs(p)
   shape=1-rdShapeHelpers.ShapeTanimotoDist(p_noh,ref)
   conf=p_noh.GetConformer(); coords=np.array([[conf.GetAtomPosition(i).x,conf.GetAtomPosition(i).y,conf.GetAtomPosition(i).z] for i in range(p_noh.GetNumAtoms())])
   atoms=pdb_atoms(f'{STRUCT}/{pdb}.pdb',comp)
   pc=atoms[atoms.record=='ATOM'][['x','y','z']].to_numpy(); d=np.sqrt(((pc[:,None,:]-coords[None,:,:])**2).sum(2))
   clashes=int((d.min(1)<2.0).sum()); min_dist=float(d.min())
   q=contacts(atoms,coords)
   residues=set(q.residue)
   bound_res=set(contacts(atoms,atoms[atoms.is_ligand][['x','y','z']].to_numpy()).residue)
   jacc=len(residues&bound_res)/len(residues|bound_res) if residues|bound_res else np.nan
   cand=(score,shape,-clashes,cid,jacc,min_dist,residues)
   if best is None or cand[:3]>best[:3]: best=cand
  except Exception as e:
   continue
 if best is None: continue
 score,shape,negclash,cid,jacc,min_dist,residues=best
 rows.append(dict(pdb=pdb,bound_ligand=name,morgan_tanimoto=tani,best_O3A_score=score,best_shape_tanimoto=shape,clashes_lt_2A=-negclash,best_conformer=cid,contact_jaccard_with_bound_ligand=jacc,min_protein_distance_A=min_dist,aligned_contact_residues=';'.join(sorted(residues))))
 print(rows[-1])
pd.DataFrame(rows).to_csv(f'{OUT}/chlorphenamine_HRH1_ligand_alignment.tsv',sep='\t',index=False)

# Pocket overlap among antagonist structures.
def normalize_residues(values):
 out=set()
 for v in values:
  parts=v.split('_')
  out.add(parts[0]+'_'+parts[2] if len(parts)>=3 else v)
 return out
ant={pdb:normalize_residues(r.contact_residues.split(';')) for pdb,r in pd.DataFrame(contact_rows).set_index('pdb').iterrows() if pdb in ['3RZE','8X63','8X64','8X5Y']}
pair=[]
for a in ant:
 for b in ant:
  if a<b:
   pair.append(dict(pdb_a=a,pdb_b=b,jaccard=len(ant[a]&ant[b])/len(ant[a]|ant[b]),shared=';'.join(sorted(ant[a]&ant[b]))))
pd.DataFrame(pair).to_csv(f'{OUT}/HRH1_antagonist_pocket_overlap.tsv',sep='\t',index=False)
print('\nANTAGONIST POCKET OVERLAP')
print(pd.DataFrame(pair).to_string(index=False))
