import gzip, xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner, substitution_matrices
from rdkit import Chem
from rdkit.Chem import inchi

m=MMCIF2Dict('data/LB7.cif'); idx=m['_pdbx_chem_comp_descriptor.type'].index('InChI'); ligand=m['_pdbx_chem_comp_descriptor.descriptor'][idx]
drug=Chem.SDMolSupplier('data/deucravacitinib.sdf',removeHs=False)[0]; stripped=Chem.Mol(drug)
for a in stripped.GetAtoms(): a.SetIsotope(0)
print('Drug record, isotope-stripped drug, PDB CCD:',inchi.MolToInchiKey(drug),inchi.MolToInchiKey(stripped),inchi.InchiToInchiKey(ligand))
print('Isotopes in drug SDF:', [(a.GetSymbol(),a.GetIsotope()) for a in drug.GetAtoms() if a.GetIsotope()])
assert inchi.MolToInchiKey(stripped)==inchi.InchiToInchiKey(ligand)
m=MMCIF2Dict('data/discovery_patent'); print('6NZP title',m['_struct.title'],'resolution',m['_refine.ls_d_res_high'])
val=ET.parse(gzip.open('data/pdbval.gz'))
for x in val.iter('ModelledSubgroup'):
 if x.get('resname')=='LB7': print('Validation',x.get('chain'),x.get('rscc'),x.get('rsr'),x.get('avgoccu'))
parser=MMCIFParser(QUIET=True)
def chains(f): return parser.get_structure(f,'data/'+f)[0]
def heavy(e): return [a for a in e.get_atoms() if a.element not in ('H','D')]
def coords(a): return np.array([x.coord for x in a])
def aa(c,lo,hi): return [r for r in c if r.id[0]==' ' and 'CA' in r and lo<=r.id[1]<=hi]
def sq(rs): return ''.join(seq1(r.resname) for r in rs)
ref=chains('discovery_patent'); ligands={}; pocket={}
for c in ref:
 la=heavy(next(r for r in c if r.resname=='LB7')); ligands[c.id]=la
 res=aa(c,0,9999); pp={}
 for r in res:
  ra=heavy(r); dm=cdist(coords(ra),coords(la)); i,j=np.unravel_index(dm.argmin(),dm.shape)
  if dm[i,j]<=4: pp[r.id[1]]=dm[i,j]; print(f'{c.id} {r.resname}{r.id[1]} {ra[i].name}:{la[j].name} {dm[i,j]:.2f} A')
 pocket[c.id]=pp
print('Shared pocket residues',sorted(pocket['A'].keys() & pocket['B'].keys()))
refres=aa(ref['A'],0,9999)
al=PairwiseAligner(mode='global'); al.substitution_matrix=substitution_matrices.load('BLOSUM62'); al.open_gap_score=-10; al.extend_gap_score=-0.5; al.end_gap_score=0
rows=[]
for name,f,c,lo,hi in [('JAK1 A','4L00.cif','A',0,9999),('JAK1 B','4L00.cif','B',0,9999),('JAK2','4FVP.cif','A',0,9999),('JAK3 predicted','JAK3.cif','A',510,810)]:
 mob=aa(chains(f)[c],lo,hi); aln=al.align(sq(refres),sq(mob))[0]
 pairs=[(refres[i],mob[j]) for i,j in zip(*aln.indices) if min(i,j)>=0]; match={a.id[1]:b for a,b in pairs}; n=len(pairs)
 print(name,'aligned',n,'identity',round(sum(a.resname==b.resname for a,b in pairs)/n,3))
 for rid,dist in pocket['A'].items():
  r=next(a for a in refres if a.id[1]==rid); p=match.get(rid)
  rows.append((name,rid,r.resname,round(dist,2),p.id[1] if p else None,p.resname if p else None,p['CA'].bfactor if (p and 'predicted' in name) else None))
t=pd.DataFrame(rows,columns=['comparison','TYK2_pos','TYK2_AA','contact_A','other_pos','other_AA','other_pLDDT']); print(t.to_string(index=False)); t.to_csv('analysis/tables/pocket.tsv',sep='\t',index=False)
