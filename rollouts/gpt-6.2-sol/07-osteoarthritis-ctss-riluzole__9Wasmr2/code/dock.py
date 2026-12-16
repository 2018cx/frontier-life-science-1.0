from pathlib import Path
import re, subprocess as sp, json, concurrent.futures as cf
import numpy as np, pandas as pd, gemmi
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
from scipy.spatial.distance import cdist
from pdbfixer import PDBFixer
from openmm.app import PDBFile
ROOT=Path('/app'); raw=ROOT/'data/raw'; d=ROOT/'analysis/docking'; d.mkdir(exist_ok=True)
mk=Path.home()/'.local/bin/mk_prepare_receptor.py'
recs={'4P6E':'2FC','6YYO':'Q1K','6YYN':'Q1E'}
def read(f):return next(m for m in Chem.SDMolSupplier(str(f),removeHs=False) if m is not None)
def save(m,path):
 prep=MoleculePreparation().prepare(m)[0]; s,good,err=PDBQTWriterLegacy.write_string(prep); assert good,err; path.write_text(s)
ligs={'riluzole':read(raw/'riluzole.sdf')}
# Positional isomers control exact composition; further analogs control scaffold and approximate size/polarity.
for name,sm in {'isomer_a':'Nc1nc2c(OC(F)(F)F)cccc2s1','isomer_b':'Nc1nc2cc(OC(F)(F)F)ccc2s1','isomer_c':'Nc1nc2cccc(OC(F)(F)F)c2s1','CF3_analog':'Nc1nc2ccc(C(F)(F)F)cc2s1','OMe_analog':'Nc1nc2ccc(OC)cc2s1','benzoxazole_analog':'Nc1nc2ccc(OC(F)(F)F)cc2o1','flutamide':'CC(C)C(=O)Nc1ccc([N+](=O)[O-])c(C(F)(F)F)c1'}.items():ligs[name]=Chem.MolFromSmiles(sm)
for l in recs.values():ligs[l]=read(raw/f'{l}_ideal.sdf')
for k,m in ligs.items():
 m=Chem.RemoveHs(m); conf=Chem.MolToSmiles(m); m=Chem.AddHs(m); m.RemoveAllConformers()
 assert AllChem.EmbedMolecule(m,randomSeed=24867)==0,k
 if AllChem.MMFFHasAllMoleculeParams(m):AllChem.MMFFOptimizeMolecule(m)
 else:AllChem.UFFOptimizeMolecule(m)
 ligs[k]=m; save(m,d/f'{k}.pdbqt'); print(k, conf, m.GetNumHeavyAtoms(), round(Descriptors.MolLogP(m),2),rdMolDescriptors.CalcTPSA(m),flush=True)
assert len({Chem.MolToSmiles(ligs[k]) for k in ['riluzole','isomer_a','isomer_b','isomer_c']})==4
coords={}; native={}; atoms={}; center={}
for r,l in recs.items():
 s=gemmi.read_structure(str(raw/f'{r}.cif')); ch=s[0][0]; lr=next(x for x in ch if x.name==l); poly=ch.get_polymer()
 ccd=gemmi.cif.read(str(raw/f'{l}.cif')).sole_block(); table=ccd.find('_chem_comp_atom.', ['atom_id','type_symbol']); pairs=[tuple(row) for row in table if row[1]!='H']; h=Chem.RemoveHs(ligs[l]); assert [a.GetSymbol().upper() for a in h.GetAtoms()]==[p[1] for p in pairs]
 obs={a.name:list(a.pos) for a in lr if not a.element.is_hydrogen and a.altloc in ('\0','A')}; xy=np.array([obs[p[0]] for p in pairs]); native[r]=Chem.Mol(h); native[r].RemoveAllConformers(); co=Chem.Conformer(len(xy))
 for j,x in enumerate(xy):co.SetAtomPosition(j,x)
 native[r].AddConformer(co)
 sg=next(a for res in poly if res.name=='CYS' and res.seqid.num==25 for a in res if a.name=='SG' and a.altloc in ('\0','A'))
 atoms[r]=[(f'{res.name}{res.seqid.num}',list(a.pos)) for res in poly for a in res if not a.element.is_hydrogen and a.altloc in ('\0','A')]
 coords[r]=np.array(list(sg.pos));center[r]=(xy.max(0)+xy.min(0))/2
 print('site',r,s.resolution,ch.name,l,'SG',coords[r], 'center',center[r],'extent',xy.ptp(axis=0) if np.__version__.startswith('1.') else np.ptp(xy,axis=0),flush=True)
 ch.name='A'; s.remove_alternative_conformations(); s.remove_ligands_and_waters(); s.remove_hydrogens()
 for c in list(s[0])[1:]:s[0].remove_chain(c.name)
 s.write_minimal_pdb(str(d/f'{r}_stripped.pdb'))
 fixer=PDBFixer(filename=str(d/f'{r}_stripped.pdb')); fixer.findMissingResidues(); fixer.missingResidues={}; fixer.findMissingAtoms(); print(r,'repairs',[(str(k),[v.name for v in a]) for k,a in fixer.missingAtoms.items()], flush=True); fixer.addMissingAtoms(seed=18527)
 with (d/f'{r}.pdb').open('w') as w:PDBFile.writeFile(fixer.topology,fixer.positions,w,keepIds=True)
 cmd=[str(mk),'--read_pdb',str(d/f'{r}.pdb'),'-o',str(d/r),'-p','--default_altloc','A']
 p=sp.run(cmd,stdout=sp.PIPE,stderr=sp.STDOUT,text=True); (d/f'{r}_prep.log').write_text(p.stdout)
 if p.returncode:raise RuntimeError(p.stdout)
def run(item):
 r,l,seed=item; out=d/f'{r}_{l}_{seed}.pdbqt'; ctr=center[r]
 cmd=[str(raw/'vina_native'),'--receptor',str(d/f'{r}.pdbqt'),'--ligand',str(d/f'{l}.pdbqt'),'--out',str(out),'--cpu','1','--exhaustiveness','8','--num_modes','12','--energy_range','6','--seed',str(seed)]
 for axis,num in zip('xyz',ctr):cmd+=['--center_'+axis,str(num),'--size_'+axis,'22']
 p=sp.run(cmd,stdout=sp.PIPE,stderr=sp.STDOUT,text=True);(out.with_suffix('.log')).write_text(p.stdout);p.check_returncode()
 scores=[float(x) for x in re.findall(r'REMARK VINA RESULT:\s*([-\d.]+)',out.read_text())]
 pose=PDBQTMolecule.from_file(str(out),skip_typing=True); mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(pose)[0]); assert len(scores)==mol.GetNumConformers()
 rows=[]
 for idx,(score,co) in enumerate(zip(scores,mol.GetConformers())):
  xyz=co.GetPositions(); rr=np.nan
  if l==recs[r]:rr=min(Chem.rdMolAlign.CalcRMS(mol,native[r],prbId=idx),99.)
  # Closest riluzole heavy atom and residues with any heavy atom within 4 A.
  distances=np.linalg.norm(xyz-coords[r],axis=1); near=int(distances.argmin()); contact=cdist(xyz,[a[1] for a in atoms[r]]).min(axis=0)
  residues=','.join(sorted({a[0] for a,dd in zip(atoms[r],contact) if dd<=4}))
  rows.append(dict(receptor=r,ligand=l,seed=seed,rank=idx+1,score=score,native_rmsd=rr,SG_A=distances[near],nearest_atom=mol.GetAtomWithIdx(near).GetSymbol(),residues=residues))
 return rows
jobs=[(r,l,seed) for r in recs for l in ligs if l not in recs.values() or l==recs[r] for seed in (49213,98129)]
with cf.ThreadPoolExecutor(2) as ex: rows=[y for x in ex.map(run,jobs) for y in x]
f=pd.DataFrame(rows);f.to_csv(ROOT/'analysis/tables/docking.tsv',sep='\t',index=False)
print('top scores by seed')
print(f[f['rank']==1].pivot(index='ligand',columns=['receptor','seed'],values='score').to_string())
print(f[(f.ligand=='riluzole') & (f['rank']==1)].to_string(index=False))
print('positive redocks')
print(f[f.native_rmsd.notna()].groupby(['receptor','seed']).apply(lambda x: x.iloc[[0,int(np.argmin(x.native_rmsd))]][['rank','score','native_rmsd']].to_numpy().tolist(),include_groups=False).to_string())
