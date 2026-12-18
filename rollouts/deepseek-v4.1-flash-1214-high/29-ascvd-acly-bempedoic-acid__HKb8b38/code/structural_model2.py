import json
import numpy as np,gemmi
from scipy.spatial import cKDTree
from rdkit import Chem
from rdkit.Chem import rdFMCS,rdMolAlign,Descriptors,rdMolDescriptors
confs=[x for x in Chem.SDMolSupplier('/app/analysis/bempedoic_coa_conformers.sdf',removeHs=True) if x is not None]
q=Chem.MolFromMolFile('/app/analysis/q5b_bound.sdf',sanitize=True,removeHs=True)
coa=Chem.RemoveHs(Chem.MolFromMolFile('/app/analysis/coenzyme_a.sdf',sanitize=True))
mcs=rdFMCS.FindMCS([coa,q],atomCompare=rdFMCS.AtomCompare.CompareElements,bondCompare=rdFMCS.BondCompare.CompareOrderExact,timeout=120)
sm=Chem.MolFromSmarts(mcs.smartsString)
ams=coa.GetSubstructMatches(sm,uniquify=False,maxMatches=100); bms=q.GetSubstructMatches(sm,uniquify=False,maxMatches=100)
assert mcs.numAtoms==48,(mcs.numAtoms,len(ams),len(bms))
maps=[[(a,b) for a,b in zip(am,bm)] for am in ams for bm in bms]
# chain-A protein heavy atoms and residue labels
st=gemmi.read_structure('/app/analysis/7rig.cif'); P=[]; labels=[]
for r in st[0]['A']:
 if r.entity_type==gemmi.EntityType.Polymer and r.name!='HOH':
  for a in r:
   if a.element.name!='H': P.append((a.pos.x,a.pos.y,a.pos.z)); labels.append(r.seqid.num)
tree=cKDTree(np.array(P))
# Choose chemically mapped CoA symmetry for describing bound citryl atoms
_,mp0=min((rdMolAlign.AlignMol(Chem.Mol(confs[0]),q,atomMap=mp),mp) for mp in maps)
qmap={b for a,b in mp0}; cit_indices=[i for i in range(q.GetNumAtoms()) if i not in qmap]
C=np.array(q.GetConformer().GetPositions())[cit_indices]
cdist,_=tree.query(C,k=1); cit_contacts=set()
for x in C:
 for j in tree.query_ball_point(x,4.0): cit_contacts.add(labels[j])
# score each BA-CoA conformer after best alignment of all 48 CoA atoms
ba=list(range(48,len(confs[0].GetAtoms()))); rows=[]
for i,m in enumerate(confs):
 best=None
 for mp in maps:
  x=Chem.Mol(m); rms=rdMolAlign.AlignMol(x,q,atomMap=mp)
  if best is None or rms<best[0]: best=(rms,x)
 rms,x=best; X=np.array(x.GetConformer().GetPositions())[ba]
 dist,_=tree.query(X,k=1); contacts=set()
 for p in X:
  for j in tree.query_ball_point(p,4.0): contacts.add(labels[j])
 rows.append({'i':i,'core_rmsd':rms,'clash2':int((dist<2).sum()),'clash25':int((dist<2.5).sum()),'min_dist':float(dist.min()),'contacts':sorted(contacts),'ncontacts':len(contacts)})
rows.sort(key=lambda x:x['core_rmsd'])
bestcore=rows[0]
# Also show best steric pose among core RMS <2.0, if any
fits=[x for x in rows if x['core_rmsd']<2.0]
bestfit=min(fits,key=lambda x:(x['clash2'],x['clash25'],-x['ncontacts'])) if fits else None
summary={'structure':'7RIG chain A, cryo-EM 2.2 A; bound Q5B=(3S)-citryl-CoA','citryl':{'heavy_atoms':len(cit_indices),'clash_lt2':int((cdist<2).sum()),'clash_lt2_5':int((cdist<2.5).sum()),'min_dist':float(cdist.min()),'contacts_4A':sorted(cit_contacts)},'acly_coa_mcs_atoms':mcs.numAtoms,'bacoA':{'heavy_atoms':len(confs[0].GetAtoms()),'formula':rdMolDescriptors.CalcMolFormula(confs[0]),'mass':Descriptors.MolWt(confs[0]),'conformers':len(rows),'closest_core_pose':bestcore,'conformers_core_rmsd_lt2':len(fits),'best_fit_among_core_rmsd_lt2':bestfit,'no_clash2_all':sum(x['clash2']==0 for x in rows),'no_clash25_all':sum(x['clash25']==0 for x in rows)},'interpretation':'rigid alignment of shared CoA graph; no docking energy, solvation, protonation, ligand strain, or MD'}
json.dump(summary,open('/app/analysis/structural_model_summary2.json','w'),indent=2)
print(json.dumps(summary,indent=2))
