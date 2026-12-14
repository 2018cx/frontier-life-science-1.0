import json, math
from pathlib import Path
import numpy as np, pandas as pd
from Bio.PDB import PDBParser, NeighborSearch
from Bio.Align import PairwiseAligner
from Bio.SVDSuperimposer import SVDSuperimposer
from Bio.SeqUtils import seq1
import requests

D=Path('/app/data'); R=Path('/app/analysis/results')
parser=PDBParser(QUIET=True)
st=parser.get_structure('6F7B',str(D/'6F7B.pdb'))
chain=st[0]['A']
lig=[r for r in chain if r.resname=='CVQ']
assert len(lig)==1
lig=lig[0]
protein=[r for r in chain if r.id[0]==' ']
print('protein residues',len(protein),'range',protein[0].id,protein[-1].id,'ligand atoms',len(lig))
ns=NeighborSearch(list(chain.get_atoms()))
contacts=[]
for a in lig.get_atoms():
 if a.element=='H': continue
 near=ns.search(a.coord,4.0,level='A')
 for b in near:
  if b.get_parent().id[0]!=' ': continue
  dist=float(np.linalg.norm(a.coord-b.coord))
  if dist<=4.0:
   contacts.append({'ligand_atom':a.name,'ligand_element':a.element,'protein_atom':b.name,'protein_element':b.element,'residue':b.get_parent().resname,'residue_number':b.get_parent().id[1],'distance_A':dist})
c=pd.DataFrame(contacts).sort_values('distance_A')
c.to_csv(R/'bay_bub1_contacts_le4A.csv',index=False)
print('CONTACTS <=4A',len(c)); print(c.head(40).to_string(index=False))
# Hydrogen bonds using heavy-atom distance and chemistry-specific cutoffs.
hb=[]
for a in lig.get_atoms():
 if a.element not in ['N','O']: continue
 for b in ns.search(a.coord,3.6,level='A'):
  if b.get_parent().id[0]!=' ' or b.element not in ['N','O']: continue
  d=float(np.linalg.norm(a.coord-b.coord))
  if d<=3.6:
   hb.append({'ligand_atom':a.name,'ligand_element':a.element,'protein_atom':b.name,'protein_element':b.element,'residue':b.get_parent().resname,'residue_number':b.get_parent().id[1],'distance_A':d})
h=pd.DataFrame(hb).sort_values('distance_A'); h.to_csv(R/'bay_bub1_polar_contacts_le3p6A.csv',index=False)
print('POLAR CONTACTS <=3.6A',len(h)); print(h.to_string(index=False))
# Ligand centroid and pocket distances to ATP-binding residues from UniProt.
centroid=np.mean([a.coord for a in lig.get_atoms() if a.element!='H'],axis=0)
pocket={}
for resnum in [793,801,821,849]:
 matches=[r for r in protein if r.id[1]==resnum]
 if matches:
  r=matches[0]; ds=[float(np.linalg.norm(a.coord-centroid)) for a in r.get_atoms() if a.element!='H']
  pocket[str(resnum)]={'residue':r.resname,'min_centroid_distance_A':min(ds)}
print('ligand centroid',centroid,'pocket distances',pocket)
# Compare 6F7B to apo/phosphorylated structures by aligned C-alpha RMSD in kinase domain.
# Fetch 4QPM and 5DMZ PDB files.
for pdb in ['4QPM','5DMZ']:
 p=D/f'{pdb}.pdb'
 if not p.exists():
  r=requests.get(f'https://files.rcsb.org/download/{pdb}.pdb',timeout=120); r.raise_for_status(); p.write_bytes(r.content)
 other=parser.get_structure(pdb,str(p))
 ochains=[c for c in other[0] if c.id=='A']
 if not ochains: ochains=list(other[0])
 oc=ochains[0]; oprot=[r for r in oc if r.id[0]==' ']
 # Sequence alignment to map 6F7B residues to other structure.
 aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
 seqA=''.join(seq1(r.resname) for r in protein); seqB=''.join(seq1(r.resname) for r in oprot)
 aln=aligner.align(seqA,seqB)[0]
 mapping={}
 for (a0,a1),(b0,b1) in zip(*aln.aligned):
  for off in range(a1-a0):
   if a0+off<len(protein) and b0+off<len(oprot): mapping[protein[a0+off].id[1]]=oprot[b0+off]
 pairs=[(r,mapping[r.id[1]]) for r in protein if r.id[1] in mapping and 'CA' in r and 'CA' in mapping[r.id[1]]]
 moving=np.array([r['CA'].coord for r,m in pairs]); ref=np.array([m['CA'].coord for r,m in pairs])
 sup=SVDSuperimposer(); sup.set(ref,moving); sup.run(); rms=float(sup.get_rms())
 rot,tran=sup.get_rotran(); transformed_ligand_centroid=np.dot(centroid,rot)+tran
 adp=[r for r in oc if r.resname=='ADP']
 if adp:
  adp_centroid=np.mean([a.coord for a in adp[0].get_atoms() if a.element!='H'],axis=0)
  centroid_distance=float(np.linalg.norm(transformed_ligand_centroid-adp_centroid))
 else: adp_centroid=None; centroid_distance=None
 print(pdb,'aligned CA pairs',len(pairs),'superimposed CA RMSD_A',rms,'CVQ-ADP centroid distance_A',centroid_distance)
 pocket[pdb]={'aligned_CA_pairs':len(pairs),'superimposed_CA_RMSD_A':rms,'CVQ_to_ADP_centroid_distance_A':centroid_distance,'ADP_centroid':None if adp_centroid is None else adp_centroid.tolist()}
summary={'pdb':'6F7B','resolution_A':2.0,'ligand':'CVQ','ligand_name':'2-[3,5-bis(fluoranyl)-4-[[3-[5-methoxy-4-[(3-methoxypyridin-4-yl)amino]pyrimidin-2-yl]indazol-1-yl]methyl]phenoxy]ethanol','protein_residues':len(protein),'ligand_heavy_atoms':sum(a.element!='H' for a in lig.get_atoms()),'n_contacts_le4A':len(c),'n_polar_contacts_le3p6A':len(h),'ligand_centroid':centroid.tolist(),'pocket':pocket}
(R/'bay_bub1_structure_summary.json').write_text(json.dumps(summary,indent=2))
