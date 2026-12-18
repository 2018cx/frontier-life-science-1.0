import json,gzip,math
import numpy as np
import gemmi
from scipy.spatial import cKDTree
from rdkit import Chem
from rdkit.Chem import rdFMCS,rdMolAlign,AllChem,Descriptors,rdMolDescriptors
# structures
m=Chem.SDMolSupplier('/app/analysis/bempedoic_coa_conformers.sdf',removeHs=True)
confs=[x for x in m if x is not None]
q=Chem.MolFromMolFile('/app/analysis/q5b_bound.sdf',sanitize=True,removeHs=True)
coa=Chem.RemoveHs(Chem.MolFromMolFile('/app/analysis/coenzyme_a.sdf',sanitize=True))
# map full CoA graph to bound Q5B via exact graph MCS
mcs=rdFMCS.FindMCS([coa,q],atomCompare=rdFMCS.AtomCompare.CompareElements,bondCompare=rdFMCS.BondCompare.CompareOrderExact,timeout=120)
sm=Chem.MolFromSmarts(mcs.smartsString)
ams=coa.GetSubstructMatches(sm,uniquify=False,maxMatches=100)
bms=q.GetSubstructMatches(sm,uniquify=False,maxMatches=100)
# CoA atoms in metabolite are first 48 graph positions; conformer objects share these indices.
# rank mappings using non-oxygen CoA atoms, avoiding phosphate oxygen symmetry
backbone_elements={6,7,15,16}
maps=[]
for am in ams:
 for bm in bms:
  mp=[(a,b) for a,b in zip(am,bm) if coa.GetAtomWithIdx(a).GetAtomicNum() in backbone_elements]
  if len(mp)<20: continue
  # use first conformer only to rank symmetry mappings
  mm=Chem.Mol(confs[0]); r=rdMolAlign.AlignMol(mm,q,atomMap=mp)
  maps.append((r,mp))
maps.sort(key=lambda z:z[0]); maps=[x[1] for x in maps[:16]]
print('CoA/Q5B mappings',len(ams),len(bms),'top backbone RMS',maps and rdMolAlign.AlignMol(Chem.Mol(confs[0]),q,atomMap=maps[0]))
# protein heavy atoms from chain A
st=gemmi.read_structure('/app/analysis/7rig.cif')
prot=[]; resids=[]
for r in st[0]['A']:
 if r.entity_type==gemmi.EntityType.Polymer and r.name not in ['HOH']:
  for a in r:
   if a.element.name!='H': prot.append([a.pos.x,a.pos.y,a.pos.z]); resids.append((r.seqid.num,r.name,a.name))
P=np.array(prot); tree=cKDTree(P)
# ligand template non-CoA atoms are bound citryl group
map_used=set(b for a,b in maps[0]); citryl=[i for i in range(q.GetNumAtoms()) if i not in map_used]
Q=q.GetConformer(); Qc=np.array(Q.GetPositions()); C=Qc[citryl]
print('bound citryl heavy atoms',len(citryl),'formula',rdMolDescriptors.CalcMolFormula(q),'unique protein-contact residues',len(set(resids[j][0] for d,j in zip(*tree.query(C,k=1)) if d<4.0)))
# summary helper
ba_indices=list(range(48,len(confs[0].GetAtoms())))
def scoretail(X):
 dist,_=tree.query(X,k=1)
 contacts=[]
 for x in X:
  for j in tree.query_ball_point(x,4.0): contacts.append(j)
 rs=sorted(set(resids[j][0] for j in contacts if resids[j][2]=='CA' or True))
 return int((dist<2.0).sum()),int((dist<2.5).sum()),len(set(contacts)),0
# citryl control
d,_=tree.query(C,k=1); ci={j for x in C for j in tree.query_ball_point(x,4.0)}
cit=(int((d<2).sum()),int((d<2.5).sum()),len(ci),min(d) if len(d) else None)
results=[]
for k,mm in enumerate(confs):
 best=None
 for mp in maps:
  x=Chem.Mol(mm); rms=rdMolAlign.AlignMol(x,q,atomMap=mp)
  X=np.array(x.GetConformer().GetPositions())[ba_indices]
  dist,_=tree.query(X,k=1); ns=int((dist<2.0).sum()); ns25=int((dist<2.5).sum());
  # prefer steric clearance, then lower anchor backbone RMS
  key=(ns,ns25,rms)
  if best is None or key<best[0]: best=(key,rms,X,dist)
 key,rms,X,dist=best
 contacts=set()
 for x in X: contacts.update(tree.query_ball_point(x,4.0))
 results.append({'conf':k,'clash2':key[0],'clash25':key[1],'core_rmsd':rms,'tail_min_dist':float(dist.min()),'contact_atoms':len(contacts),'contact_residues':sorted(set(resids[j][0] for j in contacts)),'X':X})
results.sort(key=lambda x:(x['clash2'],x['clash25'],-len(x['contact_residues']),x['core_rmsd']))
b=results[0]
# write selected pose SDF with CoA constrained, need retain aligned best not stored. redo chosen conf/mapping
print('bound citryl: clash<2',cit[0],'clash<2.5',cit[1],'contact atoms',cit[2],'minimum distance',cit[3])
print('bempedoic-CoA model best: conformation',b['conf'],'clash<2',b['clash2'],'clash<2.5',b['clash25'],'core RMS',b['core_rmsd'],'tail min dist',b['tail_min_dist'],'contact residues',len(b['contact_residues']),b['contact_residues'])
print('bempedoic tail counts: conformers',len(results),'no <2 clash',sum(x['clash2']==0 for x in results),'no <2.5 clash',sum(x['clash25']==0 for x in results),'contact range',min(len(x['contact_residues']) for x in results),max(len(x['contact_residues']) for x in results))
# chemical geometry: bonds and formula
bms=[x for x in results]
summary={'bound_citryl':{'heavy_atoms':len(citryl),'formula_q5b':rdMolDescriptors.CalcMolFormula(q),'clash_lt2':cit[0],'clash_lt2_5':cit[1],'contact_atom_count':cit[2],'min_dist':float(cit[3])},'bempedoic_coa':{'heavy_atoms':71,'formula':rdMolDescriptors.CalcMolFormula(confs[0]),'mass':Descriptors.MolWt(confs[0]),'modeled_conformers':len(results),'modeled_conformer_clash_lt2_zero':sum(x['clash2']==0 for x in results),'modeled_conformer_clash_lt2_5_zero':sum(x['clash25']==0 for x in results),'best':{k:(v if k!='contact_residues' and k!='X' else (len(v) if k=='contact_residues' else None)) for k,v in b.items() if k!='X'},'best_contacts':b['contact_residues']},'method':'CoA graph aligned to 7RIG chain-A bound citryl-CoA; no docking energy or MD'}
json.dump(summary,open('/app/analysis/structural_model_summary.json','w'),indent=2)
