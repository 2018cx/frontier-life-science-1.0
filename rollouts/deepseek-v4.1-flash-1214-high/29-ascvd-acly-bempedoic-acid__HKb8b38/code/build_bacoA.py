from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS, Descriptors, rdMolDescriptors
from rdkit.Chem import rdMolTransforms
coa=Chem.RemoveHs(Chem.MolFromMolFile('/app/analysis/coenzyme_a.sdf',sanitize=True))
ba=Chem.RemoveHs(Chem.MolFromMolFile('/app/analysis/bempedoic_acid.sdf',sanitize=True))
# append BA atoms, removing one carboxyl hydroxyl and making the CoA thioester
rw=Chem.RWMol(coa); off=rw.GetNumAtoms()
for i,a in enumerate(ba.GetAtoms()): rw.AddAtom(Chem.Atom(a))
for b in ba.GetBonds(): rw.AddBond(b.GetBeginAtomIdx()+off,b.GetEndAtomIdx()+off,b.GetBondType())
# terminal S in CoA
S=[a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum()==16 and a.GetDegree()==1][0]
# choose a carboxyl group and remove single-bonded oxygen; preserve its carbonyl O
cands=[]
for a in ba.GetAtoms():
 if a.GetAtomicNum()==6 and a.GetDegree()==3 and sum(n.GetAtomicNum()==8 for n in a.GetNeighbors())==2:
  os=[n.GetIdx() for n in a.GetNeighbors() if n.GetAtomicNum()==8]
  singles=[o for o in os if ba.GetBondBetweenAtoms(a.GetIdx(),o).GetBondType()==Chem.BondType.SINGLE]
  if singles: cands.append((a.GetIdx(),singles[0],os))
c0,orem,carbonyls=cands[0]
rw.AddBond(S,c0+off,Chem.BondType.SINGLE)
rw.RemoveAtom(orem+off)
m=rw.GetMol()
try: Chem.SanitizeMol(m)
except Exception as e:
 print('sanitize',e); raise
m=Chem.RemoveHs(m)
print('heavy',m.GetNumAtoms(),'formula',rdMolDescriptors.CalcMolFormula(m),'mass',Descriptors.MolWt(m))
print('SMILES',Chem.MolToSmiles(m))
# keep indices stable: CoA atoms were appended first, BA atoms follow except removed oxygen.
Chem.MolToMolFile(m,'/app/analysis/bempedoic_coa_graph.sdf')
# map all CoA atoms and BA atoms by provenance (after removal, indices >off shift by one after orem)
removed=orem+off
mp_coa=list(range(off))
mp_ba=[]
for i in range(off,m.GetNumAtoms()):
 # original BA index corresponding to current index: indices < removed are i-off; indices >= removed are i-off+1
 mp_ba.append(i-off if i<removed else i-off+1)
print('CoA atoms',len(mp_coa),'BA atoms',len(mp_ba),'removed',removed,'indices',mp_ba)
# Generate anchored conformers.
ps=AllChem.ETKDGv3(); ps.randomSeed=20261217; ps.pruneRmsThresh=0.05; ps.numThreads=4
ids=AllChem.EmbedMultipleConfs(m,numConfs=500,params=ps)
print('conformers',len(ids))
w=Chem.SDWriter('/app/analysis/bempedoic_coa_conformers.sdf')
for cid in ids: w.write(m,confId=cid)
w.close()
import json
json.dump({'mp_coa':mp_coa,'mp_ba':mp_ba,'removed_merged_index':removed},open('/app/analysis/bempedoic_coa_map.json','w'))
