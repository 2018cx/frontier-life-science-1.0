from pathlib import Path
import json,csv,collections
import numpy as np
from Bio.PDB import MMCIFParser,Superimposer
from scipy.spatial.distance import cdist
from Bio.Data.PDBData import protein_letters_3to1
ROOT=Path('/app/analysis/raw'); OUT=Path('/app/analysis/results')
parser=MMCIFParser(QUIET=True)
S={x:parser.get_structure(x,str(ROOT/f'{x}.cif')) for x in ['3S5Y','3GXN','3HG2']}
def residues(c):return [r for r in c if r.id[0]==' ']
def atoms(rs):return [a for r in rs for a in r if a.element not in ('H','D')]
bc=S['3S5Y'][0]['A']; br=residues(bc); lig=next(r for r in bc if r.resname=='DGJ'); la=atoms([lig]); lx=np.array([a.coord for a in la]); pa=atoms(br)
# contacts
by={}
for a in pa:
 d=float(np.min(np.linalg.norm(lx-a.coord,axis=1))); k=(a.get_parent().id[1],a.get_parent().resname);by[k]=min(d,by.get(k,1e9))
contacts=sorted([(p,n,d) for (p,n),d in by.items()],key=lambda x:x[2])
# compare all shared residues after CA fit. Keep source coordinates untouched by manually transformed vectors.
def compare(refname):
 rr=S[refname][0]['A']; rrmap={r.id[1]:r for r in residues(rr)}
 refca=[]; movca=[]; pos=[]
 for r in br:
  p=r.id[1]
  if p in rrmap and 'CA' in r and 'CA' in rrmap[p]:
   refca.append(r['CA'].coord);movca.append(rrmap[p]['CA'].coord);pos.append(p)
 refca=np.array(refca);movca=np.array(movca); c1=refca.mean(0);c2=movca.mean(0);X=movca-c2;Y=refca-c1
 u,s,v=np.linalg.svd(X.T@Y);d=np.sign(np.linalg.det(u@v));R=u@np.diag([1,1,d])@v;t=c1-c2@R
 transformed=movca@R+t; shifts=np.linalg.norm(transformed-refca,axis=1); ds=dict(zip(pos,shifts)); pocket=[ds[p] for p,n,d in contacts if d<=5 and p in ds]
 return {'reference':refname,'matched_CA':len(pos),'global_CA_RMSD_A':float(np.sqrt(np.mean(shifts**2))),'pocket_contact_CA_count':len(pocket),'pocket_contact_CA_RMSD_A':float(np.sqrt(np.mean(np.square(pocket)))),'pocket_contact_CA_mean_shift_A':float(np.mean(pocket)),'pocket_contact_CA_max_shift_A':float(np.max(pocket)),'residue_shifts':ds,'largest_shifts':sorted([(p,float(d),br[[x.id[1] for x in br].index(p)].resname) for p,d in ds.items()],key=lambda z:z[1],reverse=True)[:15]}
comp=[compare(x) for x in ['3GXN','3HG2']]
# ligand rotatable/shape data from deposited component and PubChem
summary={'bound_entry':'3S5Y','ligand_component':'DGJ','ligand_identity_check':{'DGJ_formula':json.load(open(ROOT/'DGJ_chemcomp.json'))['chem_comp']['formula'],'DGJ_inchi_key':json.load(open(ROOT/'DGJ_chemcomp.json'))['rcsb_chem_comp_descriptor']['InChIKey'],'migalastat_pubchem_CID':json.load(open(ROOT/'migalastat_pubchem.json'))['PropertyTable']['Properties'][0]['CID'],'migalastat_pubchem_formula':json.load(open(ROOT/'migalastat_pubchem.json'))['PropertyTable']['Properties'][0]['MolecularFormula'],'migalastat_pubchem_isomeric_smiles':json.load(open(ROOT/'migalastat_pubchem.json'))['PropertyTable']['Properties'][0]['SMILES']},'ligand_heavy_atoms':len(la),'pocket_contacts':contacts,'N_O_pairs_le_3.6A':[],'comparisons':comp}
for a in la:
 if a.element not in ('N','O'):continue
 for p in pa:
  if p.element not in ('N','O'):continue
  d=float(np.linalg.norm(a.coord-p.coord))
  if d<=3.6:summary['N_O_pairs_le_3.6A'].append({'ligand_atom':a.name,'ligand_element':a.element,'protein_residue':p.get_parent().id[1],'protein_resname':p.get_parent().resname,'protein_atom':p.name,'protein_element':p.element,'distance_A':d})
# Add occupancy/B factors for ligand atoms and metadata.
for name in ['3S5Y','3GXN','3HG2']:
 j=json.load(open(ROOT/f'{name}_entry.json'));summary[name]={'resolution_A':j['rcsb_entry_info']['resolution_combined'][0],'R_work':j['refine'][0].get('ls_R_factor_R_work'),'R_free':j['refine'][0].get('ls_R_factor_R_free'),'title':j['struct']['title']}
(OUT/'structural_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps({'ligand_heavy_atoms':len(la),'contacts_le4A':[(p,n,round(d,2)) for p,n,d in contacts if d<=4],'N_O_pairs':len(summary['N_O_pairs_le_3.6A']),'comparisons':[{k:v for k,v in c.items() if k!='residue_shifts'} for c in comp]},indent=2))
