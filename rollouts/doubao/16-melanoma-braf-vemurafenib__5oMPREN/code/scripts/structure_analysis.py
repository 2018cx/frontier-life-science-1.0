import numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors, DataStructs
from Bio.PDB import PDBParser

pub_block = open('vemurafenib_pubchem.sdf').read().split('$$$$')[0]
pub = Chem.MolFromMolBlock(pub_block)
pub_h = Chem.AddHs(pub, addCoords=True)
print('== PubChem reference (CID 42611257) ==')
print('SMILES:', Chem.MolToSmiles(pub))
print('formula:', rdMolDescriptors.CalcMolFormula(pub), '| heavy:', pub.GetNumHeavyAtoms())

# CCD CIF header chemistry
cif = open('032_032_cif.dat').read()
import re
for key in ['_chem_comp.id','_chem_comp.name','_chem_comp.formula','_chem_comp.mon_nstd_parent_comp_id']:
    m=re.search(re.escape(key)+r'\s+(.+)', cif)
    if m: print('CCD', key, m.group(1).strip())

# extract co-crystal ligand 032 chain A from PDB
pdb=open('3OG7.pdb').read().splitlines()
het=[l for l in pdb if l.startswith('HETATM') and l[17:20].strip()=='032']
chains=sorted(set(l[21] for l in het))
print('\nligand instances on chains:', chains, '| atoms:', len(het)//len(chains))
ligA=[l for l in het if l[21]=='A']
frag_block='\n'.join(ligA)+'\n'
frag=Chem.MolFromPDBBlock(frag_block, sanitize=False, removeHs=True)
print('co-crystal fragment heavy atoms:', frag.GetNumHeavyAtoms(), '| bonds:', frag.GetNumBonds())
try:
    mapped=AllChem.AssignBondOrdersFromTemplate(pub, frag)
    fp1=AllChem.GetMorganFingerprintAsBitVect(pub,2,2048)
    fp2=AllChem.GetMorganFingerprintAsBitVect(mapped,2,2048)
    print('bond-order assignment: OK')
    print('Morgan Tanimoto PubChem vs 3OG7 ligand:', DataStructs.TanimotoSimilarity(fp1,fp2))
    print('InChI equal:', Chem.MolToInchi(pub)==Chem.MolToInchi(mapped))
    print('InChIKey:', Chem.MolToInchiKey(pub))
except Exception as e:
    print('template assignment failed:', e)

# 3D geometry: align PubChem conformer to co-crystal coords
conf=frag.GetConformer(); P=np.array([conf.GetAtomPosition(i) for i in range(frag.GetNumAtoms())])
pc=pub.GetConformer(); Q=np.array([pc.GetAtomPosition(i) for i in range(pub.GetNumAtoms())])
# Kabsch best-fit by atom order after mapping element-sorted alignment (both same formula; use simple order match)
def kabsch(A,B):
    Ac=A-A.mean(0); Bc=B-B.mean(0)
    H=Ac.T@Bc; U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d]); R=Vt.T@D@U.T
    return np.sqrt(((Ac@R.T-Bc)**2).sum(1).mean())
# match by element + greedy nearest neighbor pairing for RMSD
from scipy.spatial import cKDTree
els=[a.GetSymbol() for a in frag.GetAtoms()]; eq=[a.GetSymbol() for a in pub.GetAtoms()]
pairs=[]
for el in set(els):
    ia=[i for i,e in enumerate(els) if e==el]; ib=[i for i,e in enumerate(eq) if e==el]
    tree=cKDTree(Q[ib]); d,idx=tree.query(P[ia],k=1)
    d=np.atleast_1d(d); idx=np.atleast_1d(idx)
    for a,dd,j in zip(ia,d,idx): pairs.append((a,ib[int(j)],float(dd)))
rmsd_direct=np.sqrt(np.mean([d**2 for _,_,d in pairs]))
print('\nmean heavy-atom nearest-element distance PubChem3D vs co-crystal (no fit): %.2f A'%rmsd_direct)

# protein-ligand contacts (chain A), native BRAF numbering
parser=PDBParser(QUIET=True); struct=parser.get_structure('braf','3OG7.pdb')
model=struct[0]; prot=model['A']; ligres=[r for r in prot.get_residues() if r.get_id()[0].startswith('H_') or r.get_id()[0]=='HETATM' or r.get_resname()=='032']
ligres=[r for r in prot.get_residues() if r.get_resname()=='032'][0]
lig_xyz=np.array([a.coord for a in ligres.get_atoms() if a.element!='H'])
rows=[]
for res in prot:
    rn=res.get_id()
    if rn[0]!=' ': continue
    pxyz=np.array([a.coord for a in res.get_atoms() if a.element!='H'])
    dmin=np.sqrt(((pxyz[:,None,:]-lig_xyz[None,:,:])**2).sum(-1)).min()
    if dmin<4.0:
        rows.append((rn[1], res.get_resname(), round(float(dmin),2)))
c=pd.DataFrame(rows, columns=['BRAF_residue','aa','min_dist_A']).sort_values('min_dist_A')
print('\nprotein residues within 4.0 A of ligand (chain A, native BRAF numbering):')
print(c.to_string(index=False))
for tag,resn in [('hinge Cys532',532),('hinge Gln530',530),('DFG Asp594',594),('DFG Phe595',595),
                 ('mutation site Glu600',600),('gatekeeper Thr529',529),('alphaC Glu501',501),('Lys483',483)]:
    hit=c[c.BRAF_residue==resn]
    print(tag, '->', (str(hit.min_dist_A.iloc[0])+' A') if len(hit) else 'no contact <4A')
c.to_csv('/app/analysis/results/3og7_contacts.csv', index=False)
