"""Contact geometry from raw, unmodified biological coordinates in PDB 4OGX and 4OGY."""
import gemmi, numpy as np, pandas as pd, pathlib, json
out=pathlib.Path('/app/analysis');out.joinpath('tables').mkdir(exist_ok=True)
complexes=[('4OGX','A','H','L'),('4OGY','A','H','L'),('4OGY','B','M','N')]
summary=[];all_contacts=[];catalytic=[];exemplars=[]
for pdb,t,h,l in complexes:
 s=gemmi.read_structure('/app/data/structures/'+pdb+'.cif');s.setup_entities();s.remove_waters();s.remove_ligands_and_waters()
 model=s[0]
 residue_by_chain={c.name:[r for r in c if r.entity_type==gemmi.EntityType.Polymer] for c in model}
 # Choose the first conformer of each heavy atom and make altloc handling explicit.
 atoms={ch:[(r,a) for r in rs for a in r.first_conformer() if a.element!=gemmi.Element('H') and a.occ>0] for ch,rs in residue_by_chain.items()}
 pos={ch:np.array([[a.pos.x,a.pos.y,a.pos.z] for r,a in ats]) for ch,ats in atoms.items()}
 pairs=[]
 for c in [h,l]:
  distances=np.sqrt(((pos[t][:,None,:]-pos[c][None,:,:])**2).sum(axis=2))
  for i,j in np.argwhere(distances<=4.5):
   r1,a1=atoms[t][int(i)];r2,a2=atoms[c][int(j)]
   pairs.append({'pdb':pdb,'complex':t+'-'+h+l,'target_res':f'{r1.name}{r1.seqid.num}','target_num':r1.seqid.num,'target_atom':a1.name,
      'antibody_chain':c,'antibody_res':f'{r2.name}{r2.seqid.num}','antibody_num':r2.seqid.num,'antibody_atom':a2.name,'distance_A':round(float(distances[i,j]),3)})
 all_contacts+=pairs;df=pd.DataFrame(pairs)
 epitope=set(df.target_num);paratope=set(zip(df.antibody_chain,df.antibody_res))
 summary.append({'pdb':pdb,'complex':t+'-'+h+l,'heavy_atom_pairs_le4.5A':len(pairs),'epitope_residues_le4.5A':len(epitope),
                 'paratope_residues_le4.5A':len(paratope),'heavy_paratope':sum(x[0]==h for x in paratope),'light_paratope':sum(x[0]==l for x in paratope)})
 print('\n###',pdb,t,h,l,'contacts',len(pairs),'target interface residues',len(epitope))
 print('Epitope:',df[['target_res','target_num']].drop_duplicates().sort_values('target_num').target_res.tolist())
 print('Paratope H:',sorted(df[df.antibody_chain==h].antibody_res.unique(),key=lambda x:int(x[3:])))
 print('Paratope L:',sorted(df[df.antibody_chain==l].antibody_res.unique(),key=lambda x:int(x[3:])))
 print(df.groupby(['target_num','target_res'],as_index=False).distance_A.min().to_string(index=False))
 for site in [434,483,578]:
  if not any(r.seqid.num==site for r in residue_by_chain[t]):
   print('Missing catalytic residue:',site,'range',[(r.name,r.seqid.num) for r in residue_by_chain[t] if r.seqid.num in [430,435,480,485,575,580]])
   continue
  site_atoms=[(r,a) for r,a in atoms[t] if r.seqid.num==site]
  for atom in site_atoms:
   r,a=atom
   for c in [h,l]:
    distances=np.sqrt(((pos[c]-np.array([a.pos.x,a.pos.y,a.pos.z]))**2).sum(axis=1))
    j=int(np.argmin(distances));r2,a2=atoms[c][j]
    catalytic.append({'pdb':pdb,'complex':t+'-'+h+l,'catalytic_residue':f'{r.name}{site}','catalytic_atom':a.name,'antibody_chain':c,
                      'nearest_antibody_residue':f'{r2.name}{r2.seqid.num}','nearest_antibody_atom':a2.name,'minimum_distance_A':round(float(distances[j]),3)})
  print('Nearest catalytic atoms:',[x for x in catalytic if x['pdb']==pdb and x['complex']==t+'-'+h+l and f'{site}'==x['catalytic_residue'][3:]])
 # Structural-mechanism control: is epitope inaccessible in the unbound active KLKB1 model?
 target_only={t:residue_by_chain[t]}
pd.DataFrame(all_contacts).to_csv(out/'tables'/'antibody_target_contacts.tsv',sep='\t',index=False)
pd.DataFrame(catalytic).to_csv(out/'tables'/'catalytic_atom_nearest_antibody.tsv',sep='\t',index=False)
pd.DataFrame(summary).to_csv(out/'tables'/'interface_summary.tsv',sep='\t',index=False)
print('\nSUMMARY\n',pd.DataFrame(summary).to_string(index=False))
print('\nCATALYTIC MINIMA (serine OG only)\n',pd.DataFrame(catalytic)[lambda x:x.catalytic_atom=='OG'].to_string(index=False))
# reproducibility of same residue contacts across distinct PDB complexes
sets={pdb+'_'+t+'-'+h+l:set(x['target_num'] for x in all_contacts if x['pdb']==pdb and x['complex']==t+'-'+h+l) for pdb,t,h,l in complexes}
for name in sets:
 print('replicate interface Jaccard',name,{other:round(len(sets[name]&sets[other])/len(sets[name]|sets[other]),3) for other in sets if other!=name})
# Raw PDB sequence identity / residue ontology
for pdb in ['4OGX','4OGY','4PUB']:
 for eid in [1,2,3]:
  d=json.load(open(f'/app/data/structures/{pdb}_{eid}.json'))
  print('ENTITY',pdb,eid,d.get('rcsb_polymer_entity',{}).get('pdbx_description'),d.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids'))
