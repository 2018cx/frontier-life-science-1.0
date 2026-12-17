from pathlib import Path
import requests,json,gemmi,numpy as np
ROOT=Path('/app'); dat=ROOT/'data'; raw=dat/'raw'; raw.mkdir(exist_ok=True,parents=True)
ids=['6FS6','6FS7','6FS8','6FS9']
records=[]
for pdb in ids:
 u=f'https://data.rcsb.org/rest/v1/core/entry/{pdb}'
 r=requests.get(u,timeout=60);r.raise_for_status();(raw/f'{pdb}_entry.json').write_text(r.text);d=r.json()
 s=gemmi.read_structure(str(dat/f'{pdb}.cif'));m=s[0]
 protein_chains=[];ligand_copies=[];metals=0;occ=[];bf=[]
 for c in m:
  if any(x.entity_type==gemmi.EntityType.Polymer and x.name not in ('HOH',) for x in c):protein_chains.append(c.name)
  for res in c:
   if res.name=='E4Z':
    ligand_copies.append(c.name)
    for a in res:
     if a.element.name not in ('H','D'):occ.append(float(a.occ));bf.append(float(a.b_iso))
   if res.name=='MN':metals+=1
 records.append({'pdb':pdb,'title':d['struct']['title'],'method':d['exptl'][0]['method'],'resolution_A':d['rcsb_entry_info']['resolution_combined'][0],'protein_chain_ids':protein_chains,'protein_chain_count':len(protein_chains),'E4Z_ligand_chain_ids':ligand_copies,'E4Z_copy_count':len(ligand_copies),'Mn_atom_count':metals,'ligand_heavy_atom_occupancy_min':min(occ),'ligand_heavy_atom_occupancy_max':max(occ),'ligand_heavy_atom_B_iso_mean_A2':float(np.mean(bf))})
print(json.dumps(records,indent=2))
(ROOT/'analysis/tables').mkdir(exist_ok=True,parents=True)
(ROOT/'analysis/tables/structure_summary.json').write_text(json.dumps(records,indent=2))
