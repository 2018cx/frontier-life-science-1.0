from rdkit import Chem
from rdkit.Chem import AllChem,rdFMCS,rdMolAlign
from rdkit.Geometry import Point3D
import numpy as np
m=Chem.MolFromMolFile('/app/analysis/bempedoic_coa_graph.sdf',removeHs=False,sanitize=True) # only graph no conformer
q=Chem.MolFromMolFile('/app/analysis/q5b_bound.sdf',sanitize=True,removeHs=True)
coa=Chem.RemoveHs(Chem.MolFromMolFile('/app/analysis/coenzyme_a.sdf',sanitize=True))
mcs=rdFMCS.FindMCS([coa,q],atomCompare=rdFMCS.AtomCompare.CompareElements,bondCompare=rdFMCS.BondCompare.CompareOrderExact,timeout=60)
sm=Chem.MolFromSmarts(mcs.smartsString)
ams=coa.GetSubstructMatches(sm,uniquify=False,maxMatches=100); bms=q.GetSubstructMatches(sm,uniquify=False,maxMatches=100)
best=(999,None)
for a in ams:
 for b in bms:
  mp=list(zip(a,b)); mm=Chem.Mol(coa); r=rdMolAlign.AlignMol(mm,q,atomMap=mp)
  if r<best[0]:best=(r,mp)
print('mapping',best[0],len(best[1]))
qpos=q.GetConformer().GetPositions(); coordMap={a:Point3D(*qpos[b]) for a,b in best[1]}
# Add H; constrain all 48 CoA heavy atoms to crystallographic coordinates
mh=Chem.AddHs(m)
ids=AllChem.EmbedMultipleConfs(mh,numConfs=300,randomSeed=20261217,pruneRmsThresh=0.1,numThreads=4,useRandomCoords=True,maxAttempts=1000,coordMap=coordMap)
print('embedded',len(ids))
# Optimize tail only first with MMFF constraints on CoA atoms to improve stereochemistry but preserve anchor
props=AllChem.MMFFGetMoleculeProperties(mh)
for cid in ids:
 ff=AllChem.MMFFGetMoleculeForceField(mh,props,confId=cid)
 for a in range(48): ff.AddFixedPoint(a)
 ff.Minimize(maxIts=200)
# score fixed anchor RMS
for k,cid in enumerate(list(ids)):
 pass
pos=np.array(mh.GetConformer(ids[0]).GetPositions())
ref=np.array([[coordMap[i].x,coordMap[i].y,coordMap[i].z] for i in range(48)])
rms=np.sqrt(np.mean(np.sum((pos[:48]-ref)**2,axis=1)))
print('anchor RMS after optimize',rms)
mout=Chem.RemoveHs(mh)
w=Chem.SDWriter('/app/analysis/bempedoic_coa_anchored.sdf')
for cid in ids: w.write(mout,confId=cid)
w.close()
