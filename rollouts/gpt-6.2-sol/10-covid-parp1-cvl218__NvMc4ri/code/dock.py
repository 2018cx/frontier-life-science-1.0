from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os, re, subprocess as sp
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist

D=Path('data/raw'); W=Path('analysis/struct'); W.mkdir(exist_ok=True)
VINA=os.environ.get('VINA','/tmp/parp_tools/vina')
MEK=Path.home()/'.local/bin/mk_prepare_receptor.py'

def xyz(line):return [float(line[j:j+8]) for j in (30,38,46)]

def prep(smiles,key):
 m=Chem.AddHs(Chem.MolFromSmiles(smiles)); p=AllChem.ETKDGv3();p.randomSeed=204; assert AllChem.EmbedMolecule(m,p)==0
 assert AllChem.MMFFOptimizeMolecule(m,maxIters=1000)==0
 s,ok,msg=PDBQTWriterLegacy.write_string(MoleculePreparation().prepare(m)[0]);assert ok,msg
 (W/f'{key}.pdbqt').write_text(s)
 print(key,Chem.MolToSmiles(Chem.RemoveHs(m)),flush=True)
 return Chem.RemoveHs(m)

def receptors():
 lines=(D/'4R6E.pdb').read_text().splitlines(); d=MMCIF2Dict(str(D/'3JD.cif'))
 ndi=Chem.SDMolSupplier(str(D/'3JD_ideal.sdf'),removeHs=False)[0]; ideal=np.array([[float(x) for x in d['_chem_comp_atom.pdbx_model_Cartn_'+k+'_ideal']] for k in ['x','y','z']]).T
 assert ndi.GetNumAtoms()==len(ideal) and np.max(abs(ndi.GetConformer().GetPositions()-ideal))<0.001
 refs={}
 for ch in ['A','B']:
  prot=[i for i in lines if i.startswith('ATOM') and i[21]==ch]
  (W/f'receptor_{ch}.pdb').write_text('\n'.join(prot+['TER','END'])+'\n')
  sp.run([str(MEK),'--read_pdb',str(W/f'receptor_{ch}.pdb'),'-o',str(W/f'receptor_{ch}'),'-p','--default_altloc','A'],stdout=open(W/f'prep_{ch}.log','w'),stderr=sp.STDOUT,check=True)
  native=[i for i in lines if i.startswith('HETATM') and i[17:20]=='3JD' and i[21]==ch and i[16] in ' A']; coords={i[12:16].strip():xyz(i) for i in native}
  nh=Chem.RemoveHs(ndi); names=[n for n,e in zip(d['_chem_comp_atom.atom_id'],d['_chem_comp_atom.type_symbol']) if e!='H']; assert len(names)==nh.GetNumAtoms() and len(coords)==len(names)
  for i,n in enumerate(names):nh.GetConformer().SetAtomPosition(i,coords[n]);
  refs[ch]=(nh,np.mean(list(coords.values()),axis=0),prot)
 return refs, Chem.MolToSmiles(Chem.RemoveHs(ndi))

def run(args):
 ch,key,center,seed=args; base=W/f'{ch}_{key}_{seed}'
 v=[VINA,'--receptor',str(W/f'receptor_{ch}.pdbqt'),'--ligand',str(W/f'{key}.pdbqt'),'--cpu','1','--seed',str(seed),'--exhaustiveness','16','--num_modes','9','--energy_range','5','--out',str(base)+'.pdbqt']
 for i,a in enumerate('xyz'):v+=['--center_'+a,str(center[i]),'--size_'+a,'22']
 with open(str(base)+'.log','w') as f: sp.run(v,stdout=f,stderr=sp.STDOUT,check=True)
 return str(base)+'.pdbqt'

def amide(m):
 return m.GetSubstructMatch(Chem.MolFromSmarts('[c][CX3](=[OX1])[NX3;H2]'))

def main():
 refs,control=receptors(); mol=Chem.SDMolSupplier(str(D/'cvl.sdf'))[0]; assert Chem.MolToInchiKey(mol)=='ROBJKLPZIPNAMV-UHFFFAOYSA-N'
 cvl=Chem.MolToSmiles(mol); mh='C[NH2+]Cc1ccc(-c2cc3cc(F)cc(C(N)=O)c3o2)cc1'
 ctrl_h=Chem.RWMol(Chem.MolFromSmiles(control)); at=next(a for a in ctrl_h.GetAtoms() if a.GetSymbol()=='N' and a.GetHybridization()==Chem.HybridizationType.SP3);at.SetFormalCharge(1); Chem.SanitizeMol(ctrl_h); nir_h=Chem.MolToSmiles(ctrl_h)
 # Remove carboxamide as a motif deletion control; activity is unknown.
 sub=Chem.MolFromSmarts('[CX3](=[OX1])[NX3;H2]'); dec=Chem.MolToSmiles(Chem.DeleteSubstructs(Chem.MolFromSmiles(mh),sub));
 items={'nir_neutral':control,'nir_charged':nir_h,'cvl_neutral':cvl,'cvl_charged':mh,'desamide_charged':dec}
 assert Chem.MolFromSmiles(mh).HasSubstructMatch(sub)
 for k,s in items.items():prep(s,k)
 jobs=[(ch,k,center,s) for ch,(_,center,_) in refs.items() for k in items for s in (19,53,101)]
 if '--summarize' in os.sys.argv:
  jobs=[(ch,k,c,s) for ch,k,c,s in jobs if (W/f'{ch}_{k}_{s}.pdbqt').exists()]; files=[W/f'{ch}_{k}_{s}.pdbqt' for ch,k,c,s in jobs]
 else:
  with ThreadPoolExecutor(max_workers=6) as e: files=list(e.map(run,jobs))
 print('chain ligand seed mode score RMSD_to_crystal_A amide_rmsd_to_crystal_A amideO_Gly863N_A amideN_Gly863O_A amideN_Ser904OG_A',flush=True)
 for (ch,k,_,seed),p in zip(jobs,files):
  xt,_,pr=refs[ch]; xtp=xt.GetConformer().GetPositions(); pos=xtp[list(amide(xt))]; fs=Path(p).read_text(); scores=[float(n) for n in re.findall(r'REMARK VINA RESULT:\s+([-\d.]+)',fs)]
  ms=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(p,skip_typing=True)); assert len(ms)==1 and ms[0].GetNumConformers()==len(scores)
  m=Chem.RemoveHs(ms[0]); atoms=list(amide(m)); reference={i[17:20].strip()+str(int(i[22:26]))+i[12:16].strip():np.array(xyz(i)) for i in pr if i[16] in ' A'}
  for n,score in enumerate(scores):
   cp=m.GetConformer(n).GetPositions(); rms=np.nan; arms=np.nan; om=nm=sm=np.nan
   if k.startswith('nir'):
    qm=Chem.MolFromSmarts(rdFMCS.FindMCS([xt,m],bondCompare=rdFMCS.BondCompare.CompareOrderExact).smartsString)
    assert qm.GetNumAtoms()==xt.GetNumAtoms()==m.GetNumAtoms()
    rms=min(np.sqrt(np.mean(np.sum((xtp[list(a)]-cp[list(b)])**2,axis=1))) for a in xt.GetSubstructMatches(qm,uniquify=False) for b in m.GetSubstructMatches(qm,uniquify=False))
   if atoms:
    p1=cp[atoms]; arms=np.sqrt(np.mean(np.sum((pos-p1)**2,axis=1))); om=np.linalg.norm(p1[2]-reference['GLY863N']); nm=np.linalg.norm(p1[3]-reference['GLY863O']); sm=np.linalg.norm(p1[3]-reference['SER904OG'])
   print(ch,k,seed,n+1,score,*(f'{x:.3f}' for x in [rms,arms,om,nm,sm]))

if __name__=='__main__':main()
