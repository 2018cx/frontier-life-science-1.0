from pathlib import Path
import gemmi, numpy as np, csv, json, requests
from collections import Counter,defaultdict
from scipy.spatial.distance import cdist
ROOT=Path('/app'); dat=ROOT/'data'; out=ROOT/'analysis/tables'; out.mkdir(parents=True,exist_ok=True)
rows=[]; detailed=[]; summary=[]
for pdb in ['6FS6','6FS7','6FS8','6FS9']:
 s=gemmi.read_structure(str(dat/f'{pdb}.cif')); model=s[0]
 ligand='E4Z'
 # ligand entities in each chain; nearest protein polymer residues; chain ID pairing inferred geometrically
 ligands=[]
 proteins=[]
 for ch in model:
  for r in ch:
   if r.name==ligand:
    atoms=[a for a in r if a.element.name not in ('H','D')]
    ligands.append((ch.name,r,atoms))
   elif r.entity_type==gemmi.EntityType.Polymer and r.name not in ('HOH',):
    atoms=[a for a in r if a.element.name not in ('H','D')]
    if atoms: proteins.append((ch.name,r,atoms))
 print('\n'+pdb,'ligand copies=',len(ligands),'protein chains=',len(set(x[0] for x in proteins)))
 # each ligand, find minimum contacts with any protein chain
 for lchain,lr,la in ligands:
  xyz=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in la]); near=[]
  for pchain,pr,pa in proteins:
   pxyz=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in pa]); ds=cdist(xyz,pxyz)
   mn=float(ds.min())
   if mn < 5.0:
    k=np.unravel_index(np.argmin(ds),ds.shape)
    near.append((mn,pchain,pr,la[k[0]],pa[k[1]]))
  if not near: continue
  local=sorted(near,key=lambda x:x[0])[0][1]
  # choose polymer chain closest to ligand, usually same chain
  pchain=local
  prot=[x for x in proteins if x[0]==pchain]
  if not prot: continue
  # contacts by protein residue, minimum atom distance
  best=[]
  for c,pr,pa in prot:
   pxyz=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in pa]); ds=cdist(xyz,pxyz)
   md=float(ds.min())
   if md<5:
    i,j=np.unravel_index(np.argmin(ds),ds.shape)
    best.append((md,pr.seqid.num,pr.name,la[i].name,pa[j].name))
  best.sort()
  residues=[x for x in best if x[0]<=4.0]
  print(' ligand',lchain,lr.seqid.num,'nearest-chain',pchain,'protein within 4A',[(n,aa,round(d,2)) for d,n,aa,*_ in residues])
  def nearest(pos):
   xs=[x for x in best if x[1]==pos]
   if not xs:return None
   x=xs[0];return (round(x[0],3),x[2],x[3],x[4])
  # ligand occupancy and B-factor average; positions in B PA differ by +1
  # for four catalytic-pocket residues relative to influenza A.
  avg_occ=float(np.mean([a.occ for a in la]));avg_b=float(np.mean([a.b_iso for a in la]))
  key_positions=[38,41,80,108,119,134] if pdb in ('6FS6','6FS7') else [38,41,81,109,120,135]
  key_labels=['position_38','position_41','site_1','site_2','site_3','site_4']
  key_distances={label:nearest(pos) for label,pos in zip(key_labels,key_positions)}
  summary.append(dict(pdb=pdb,ligand_chain=lchain,protein_chain=pchain,ligand_auth_seq=lr.seqid.num,ligand_atom_n=len(la),avg_occ=avg_occ,avg_b=avg_b,protein_residues_within_4A=len(residues),protein_residues_within_5A=sum(x[0]<=5 for x in best),contacts4=';'.join(f'{aa}{n}:{d:.2f}' for d,n,aa,*_ in residues),**key_distances))
  for d,n,aa,laa,paa in best:
   if d<=5.0:detailed.append(dict(pdb=pdb,ligand_chain=lchain,protein_chain=pchain,position=n,residue=aa,min_dist=d,ligand_atom=laa,protein_atom=paa))
with open(out/'structure_ligand_contacts.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=summary[0].keys());w.writeheader();w.writerows(summary)
with open(out/'structure_contact_detail.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=detailed[0].keys());w.writeheader();w.writerows(detailed)
print('\nrepresentative per structure:')
seen=set()
for x in summary:
 if x['pdb'] not in seen: print(json.dumps(x,sort_keys=True));seen.add(x['pdb'])
# download compound entity description & active-metabolite PubChem records
for url,path in [
 ('https://files.rcsb.org/ligands/download/E4Z.cif',dat/'E4Z.cif'),
 ('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baloxavir%20acid/property/CanonicalSMILES,IsomericSMILES,InChIKey,MolecularFormula/JSON',dat/'pubchem_baloxavir_acid.json'),
 ('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baloxavir%20acid/SDF?record_type=2d',dat/'pubchem_baloxavir_acid.sdf')]:
 r=requests.get(url,timeout=90);r.raise_for_status();path.write_bytes(r.content);print('download',path,len(r.content))
